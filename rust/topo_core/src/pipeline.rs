//! 参数模型 + 全流程编排（自适应 DEM 地形部位划分管线）。
//!
//! pipeline 只负责编排、进度、取消与成果写出; 全部算法在 input/scale/
//! hydro/ridge/slope_unit/geomorphon/slope_position/basin/postprocess。
//! 阶段顺序固定: 输入 -> 双表面 -> 水文 -> 金字塔 -> 形态层 -> 脊线/单元
//! -> 几何 -> 形态证据/隶属度 -> 盆地 -> 组合清理 -> 上采样 -> 写出。

use crate::basin::{detect_basins, BasinConfig, BasinResult};
use crate::error::{CoreError, Result};
use crate::geomorphon::adaptive_morphology_evidence;
use crate::fine_position::build_fine_position;
use crate::geotiff::{self, GeoMeta};
use crate::hydro::{build_hydro, HydroConfig};
use crate::input::{
    prepare_input, prepare_values_with_valid, InputConfig, PreparedDem, RasterShape,
};
#[allow(unused_imports)]
use crate::hydro::hand_to_stream;
use crate::ridge::build_ridges;
use crate::scale::{build_scale_pyramid, usable_scales};
use crate::slope_position::{classify_fused_positions, FusedPositionInput, SlopePosition};
use crate::slope_unit::{build_slope_geometry, build_slope_units};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};

/// 盆地保留倾向(设计规格 19 节: 普通 UI 参数)
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum BasinTendency {
    Strict,
    Standard,
    Loose,
}

/// 分析精细度预设(设计规格 19 节: 普通 UI 参数)
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum PrecisionPreset {
    Fast,
    Standard,
    Detailed,
}

/// 研究模式高级参数(物理单位)
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AdvancedParams {
    /// 粗层分析分辨率(米)
    pub coarse_res_m: f64,
    /// 水文最大直接填深(米)
    pub hydro_z_limit_m: f32,
    /// 尺度增长率收敛阈值
    pub scale_growth_threshold: f32,
    /// 低起伏判据(米, HAND/位置融合权重过渡)
    pub low_relief_m: f32,
    /// 丘陵海拔上限(米)
    pub hill_elevation_max_m: f32,
    /// 嵌套河网面积等级(平方千米, 严格递增)
    pub stream_areas_km2: [f64; 4],
}

impl Default for AdvancedParams {
    fn default() -> Self {
        AdvancedParams {
            coarse_res_m: 25.0,
            hydro_z_limit_m: 15.0,
            scale_growth_threshold: 0.15,
            low_relief_m: 20.0,
            hill_elevation_max_m: 500.0,
            stream_areas_km2: [0.05, 0.20, 1.00, 5.00],
        }
    }
}

/// 运行参数(全部物理单位)
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Params {
    pub dem_path: String,
    pub out_dir: String,
    pub precision: PrecisionPreset,
    pub basin_tendency: BasinTendency,
    /// 最小盆地面积(平方米)
    pub basin_min_area_m2: f64,
    /// 后处理强度(0..2, 1=标准)
    pub postprocess_strength: f64,
    pub write_diagnostics: bool,
    pub advanced: AdvancedParams,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            dem_path: String::new(),
            out_dir: String::new(),
            precision: PrecisionPreset::Standard,
            basin_tendency: BasinTendency::Standard,
            basin_min_area_m2: 66_666.67,
            postprocess_strength: 1.0,
            write_diagnostics: true,
            advanced: AdvancedParams::default(),
        }
    }
}

/// 预设解析结果(任务 13 的参数效应测试锚点)
#[derive(Debug, Clone, PartialEq)]
pub struct ResolvedParams {
    pub coarse_res_m: f64,
    /// 尺度族上下限(米)
    pub scale_min_m: f64,
    pub scale_max_m: f64,
    /// 分带写出缓冲边长(像元)
    pub tile_edge: usize,
}

impl Params {
    /// 预设映射: Fast=max(res,50)/250-4000/1024, Standard=max(res,25)/
    /// 125-4000/1024, Detailed=max(res,10)/125-8000/768
    pub fn resolved(&self) -> Result<ResolvedParams> {
        if !(0.05..=2.0).contains(&self.postprocess_strength) {
            return Err(CoreError::Invalid(format!(
                "后处理强度必须在 0.05..2 (观测 {})",
                self.postprocess_strength
            )));
        }
        if self.basin_min_area_m2 <= 0.0 {
            return Err(CoreError::Invalid("最小盆地面积必须为正".into()));
        }
        let res = 5.0; // 实际分辨率在输入就绪后由 resolved_with 替换
        Ok(self.resolved_with(res))
    }

    /// 输入就绪后的解析(分辨率来自真实 DEM)
    pub fn resolved_with(&self, native_res_m: f64) -> ResolvedParams {
        let (coarse, smin, smax, tile) = match self.precision {
            PrecisionPreset::Fast => {
                (native_res_m.max(50.0), 250.0, 4000.0, 1024usize)
            }
            PrecisionPreset::Standard => {
                (native_res_m.max(25.0), 125.0, 4000.0, 1024)
            }
            PrecisionPreset::Detailed => {
                (native_res_m.max(10.0), 125.0, 8000.0, 768)
            }
        };
        ResolvedParams {
            coarse_res_m: coarse,
            scale_min_m: smin,
            scale_max_m: smax,
            tile_edge: tile,
        }
    }
}

pub struct Progress {
    pub stage: String,
    pub pct: f32,
    pub msg: String,
}

pub struct Outputs {
    pub terrain: Vec<u8>,
    pub subclass: Vec<u8>,
    pub confidence: Vec<f32>,
    pub meta5: GeoMeta,
    pub report: String,
    /// (类编码, 面积km²), 按业务顺序
    pub stats: Vec<(u8, f64)>,
}

/// 粗层诊断(25m 分析网格)
#[derive(Debug, Clone, Default)]
pub struct CoarseDiagnosticLayers {
    pub hydro_conditioning_depth: Vec<f32>,
    pub stream_level: Vec<u8>,
    pub stream_reach: Vec<u32>,
    pub ridge_mask: Vec<u8>,
    pub slope_unit: Vec<u32>,
    pub adaptive_peak_seed: Vec<u8>,
    pub mountain_unit: Vec<u32>,
    pub adaptive_scale_m: Vec<f32>,
    pub hand_m: Vec<f32>,
    pub q_hydro: Vec<f32>,
    pub q_unit: Vec<f32>,
    pub basin_closed_candidate: Vec<u8>,
    pub basin_open_valley_candidate: Vec<u8>,
    pub basin_object_id: Vec<u32>,
}

/// 原生诊断(5m 网格)
#[derive(Debug, Clone, Default)]
pub struct NativeDiagnosticLayers {
    pub normalized_tpi_fine: Vec<f32>,
    pub q_fused: Vec<f32>,
    pub slope_position_native_raw: Vec<u8>,
    pub basin_mask: Vec<u8>,
}

/// 全部诊断图层
#[derive(Debug, Clone, Default)]
pub struct DiagnosticLayers {
    pub coarse: CoarseDiagnosticLayers,
    pub native: NativeDiagnosticLayers,
}

/// 数组级管线输出(测试与编排共用)
pub struct ArrayOutputs {
    /// 原生分辨率最终编码
    pub terrain: Vec<u8>,
    pub geomorph_subclass: Vec<u8>,
    pub confidence: Vec<f32>,
    pub diagnostics: DiagnosticLayers,
    /// (编码, 像元数)
    pub stats: Vec<(u8, f64)>,
    pub report: String,
    pub native_shape: RasterShape,
    /// 诊断层网格(粗层)
    pub coarse_shape: RasterShape,
    pub coarse_meta: GeoMeta,
}

/// 检查取消
fn check(cancelled: &AtomicBool) -> Result<()> {
    if cancelled.load(Ordering::Relaxed) {
        return Err(CoreError::Cancelled);
    }
    Ok(())
}

/// 数组级端到端管线(测试入口与文件编排的共用主体)
pub fn run_arrays_for_test(
    dem: &[f32],
    _valid: &[bool],
    shape: RasterShape,
    params: &Params,
) -> Result<ArrayOutputs> {
    let cancelled = AtomicBool::new(false);
    run_arrays(dem, _valid, shape, params, &cancelled, &|_| true)
}

/// 数组级管线主体
pub fn run_arrays(
    dem: &[f32],
    valid: &[bool],
    shape: RasterShape,
    params: &Params,
    cancelled: &AtomicBool,
    progress: &dyn Fn(&Progress) -> bool,
) -> Result<ArrayOutputs> {
    let mut stage_times: Vec<(String, f32)> = Vec::new();
    let mut t0 = std::time::Instant::now();
    let say = |pct: f32, stage: &str, msg: &str| -> Result<()> {
        check(cancelled)?;
        progress(&Progress {
            stage: stage.to_string(),
            pct,
            msg: msg.to_string(),
        });
        Ok(())
    };

    // ---- 1 原生 DEM 与有效掩膜 ----
    say(4.0, "输入", "构建有效掩膜与地貌表面...")?;
    let prepared = prepare_values_with_valid(dem.to_vec(), valid, demo_meta(shape)?, &InputConfig::default())?;
    let resolved = params.resolved_with(prepared.shape.resolution_m);
    let native_shape = prepared.shape;
    let nn = native_shape.width * native_shape.height;
    stage_times.push(("输入与双表面".into(), t0.elapsed().as_secs_f32()));
    t0 = std::time::Instant::now();

    // ---- 2 粗层水文与 reach 网络 ----
    say(12.0, "水文", "有界修正 + 嵌套河网 + reach 分段...")?;
    let hcfg = HydroConfig {
        coarse_res_m: resolved.coarse_res_m,
        z_limit_m: params.advanced.hydro_z_limit_m,
        stream_areas_km2: params.advanced.stream_areas_km2,
    };
    let hydro = build_hydro(&prepared, &hcfg)?;
    let cw = hydro.shape.width;
    let ch = hydro.shape.height;
    let cn = cw * ch;
    let (coarse, coarse_valid) = coarse_average(&prepared, resolved.coarse_res_m, cw, ch);
    stage_times.push(("水文与 reach".into(), t0.elapsed().as_secs_f32()));
    t0 = std::time::Instant::now();

    // ---- 3 尺度金字塔与标准形态 ----
    say(24.0, "尺度", "多尺度稳健金字塔...")?;
    let pyramid = build_scale_pyramid(
        &coarse,
        &coarse_valid,
        hydro.shape,
        params.advanced.scale_growth_threshold,
    )?;
    let scales_all = usable_scales(hydro.shape);
    let scales: Vec<f64> = scales_all
        .iter()
        .copied()
        .filter(|&r| r >= resolved.scale_min_m && r <= resolved.scale_max_m)
        .collect();
    let scales = if scales.len() < 3 { scales_all } else { scales };
    let morph = adaptive_morphology_evidence(
        &coarse,
        &coarse_valid,
        hydro.shape,
        &pyramid.characteristic_scale_m,
        &scales,
    )?;
    stage_times.push(("尺度与形态".into(), t0.elapsed().as_secs_f32()));
    t0 = std::time::Instant::now();

    // ---- 4 reach 分水脊线与水文坡面单元 ----
    say(36.0, "脊线", "reach 贡献区分水 + 水文单元...")?;
    let ridges =
        build_ridges(&coarse, &coarse_valid, &hydro, &pyramid, &morph.form)?;
    let units = build_slope_units(&coarse, &coarse_valid, &hydro, &ridges, &pyramid)?;
    stage_times.push(("脊线与单元".into(), t0.elapsed().as_secs_f32()));
    t0 = std::time::Instant::now();

    // ---- 5 自适应峰顶 watershed 与最终坡面单元 ----
    say(44.0, "山体", "自适应峰顶 watershed 细分...")?;
    // (build_slope_units 内部已完成山体交集)
    // ---- 6 粗层 q_hydro/q_unit 并连续上采样 ----
    say(52.0, "几何", "约束距离 + q_hydro/q_unit...")?;
    let geom = build_slope_geometry(
        &coarse,
        &coarse_valid,
        &units,
        &hydro,
        &pyramid,
        params.advanced.low_relief_m,
    )?;
    // q_hydro 3x3 中值平滑(锚点切换椒盐抑制)
    let q_hydro_smooth = {
        let mut buf = geom.q_hydro.clone();
        for y in 1..ch - 1 {
            for x in 1..cw - 1 {
                let i = y * cw + x;
                let mut nbr: Vec<f32> = Vec::with_capacity(9);
                for dy in -1i64..=1 {
                    for dx in -1i64..=1 {
                        let j = (y as i64 + dy) as usize * cw + (x as i64 + dx) as usize;
                        if coarse_valid[j] && geom.q_hydro[j].is_finite() {
                            nbr.push(geom.q_hydro[j]);
                        }
                    }
                }
                nbr.sort_by(|a, b| a.partial_cmp(b).unwrap());
                if let Some(mid) = nbr.get(nbr.len() / 2) {
                    if mid.is_finite() {
                        buf[i] = *mid;
                    }
                }
            }
        }
        buf
    };
    let q_hydro_native = upsample(
        &q_hydro_smooth,
        cw,
        ch,
        resolved.coarse_res_m,
        native_shape.width,
        native_shape.height,
        native_shape.resolution_m,
    );
    let q_unit_native = upsample(
        &geom.q_unit,
        cw,
        ch,
        resolved.coarse_res_m,
        native_shape.width,
        native_shape.height,
        native_shape.resolution_m,
    );
    let scale_native = upsample(
        &geom.adaptive_scale_m,
        cw,
        ch,
        resolved.coarse_res_m,
        native_shape.width,
        native_shape.height,
        native_shape.resolution_m,
    );
    stage_times.push(("约束几何".into(), t0.elapsed().as_secs_f32()));
    t0 = std::time::Instant::now();

    // ---- 7 原生 NTPI/细形态与融合隶属度 ----
    say(60.0, "融合", "原生细尺度 NTPI + 三源融合...")?;
    // 粗层初步融合(供盆地粗层 q 判据与低置信图)
    let coarse_fine_stub = crate::fine_position::FinePositionEvidence {
        normalized_tpi: vec![f32::NAN; cn],
        q_fine: vec![f32::NAN; cn],
        slope_deg: morph.slope_deg.clone(),
        selected_radius_m: vec![f32::NAN; cn],
        fine_form: morph.form.clone(),
        strong_upper: vec![false; cn],
        strong_lower: vec![false; cn],
    };
    let coarse_fused = classify_fused_positions(FusedPositionInput {
        q_hydro: &q_hydro_smooth,
        q_unit: &geom.q_unit,
        fine: &coarse_fine_stub,
        valid: &coarse_valid,
    })?;
    // 粗置信/形态上采样到原生
    let coarse_conf_native = upsample(
        &coarse_fused.confidence,
        cw,
        ch,
        resolved.coarse_res_m,
        native_shape.width,
        native_shape.height,
        native_shape.resolution_m,
    );
    let coarse_form_native: Vec<crate::geomorphon::Landform> = (0..nn)
        .map(|i| {
            // 最近邻上采样粗形态
            let sx = (((i % native_shape.width) as f64 * native_shape.resolution_m
                / resolved.coarse_res_m) as usize)
                .min(cw - 1);
            let sy = (((i / native_shape.width) as f64 * native_shape.resolution_m
                / resolved.coarse_res_m) as usize)
                .min(ch - 1);
            morph.form[sy * cw + sx]
        })
        .collect();
    let fine = build_fine_position(
        &prepared.raw,
        &prepared.valid,
        native_shape,
        &scale_native,
        &coarse_conf_native,
        &coarse_form_native,
    )?;
    // 上采样中间场即刻释放(峰值内存控制, 规格 6 GiB)
    drop(scale_native);
    drop(coarse_conf_native);
    drop(coarse_form_native);
    let fused = classify_fused_positions(FusedPositionInput {
        q_hydro: &q_hydro_native,
        q_unit: &q_unit_native,
        fine: &fine,
        valid: &prepared.valid,
    })?;
    stage_times.push(("原生融合".into(), t0.elapsed().as_secs_f32()));
    t0 = std::time::Instant::now();

    // ---- 8 盆地: 粗层检测 + 原生重建 ----
    say(70.0, "盆地", "双分支候选 + 对象检验 + 原生重建...")?;
        let slope_p90_coarse = coarse_slope_p90(&coarse, &coarse_valid, &prepared, hydro.shape, resolved.coarse_res_m);
    // 原生 q_fused 均值聚合到粗层(粗层盆地判据用)
    let q_fused_coarse: Vec<f32> = {
        let mut out = vec![f32::NAN; cn];
        let edge = |i: usize, total: usize| -> (usize, usize) {
            let s2 = ((i as f64 * resolved.coarse_res_m / native_shape.resolution_m).round()
                as usize)
                .min(total);
            let e2 = (((i + 1) as f64 * resolved.coarse_res_m / native_shape.resolution_m)
                .round() as usize)
                .min(total)
                .max(s2 + 1)
                .min(total.max(s2));
            (s2, e2.min(total))
        };
        for cy in 0..ch {
            let (y0, y1) = edge(cy, native_shape.height);
            for cx in 0..cw {
                let (x0, x1) = edge(cx, native_shape.width);
                let (mut sum, mut c) = (0f64, 0u32);
                for y in y0..y1 {
                    let vrow = &fused.q_fused[y * native_shape.width..(y + 1) * native_shape.width];
                    let okrow = &prepared.valid[y * native_shape.width..(y + 1) * native_shape.width];
                    for (x, v) in vrow[x0..x1].iter().enumerate() {
                        if okrow[x0 + x] && v.is_finite() {
                            sum += *v as f64;
                            c += 1;
                        }
                    }
                }
                if c > 0 {
                    out[cy * cw + cx] = (sum / c as f64) as f32;
                }
            }
        }
        out
    };
    let basin = detect_basins(
        &coarse,
        &coarse_valid,
        hydro.shape,
        &hydro,
        &units,
        &geom,
        &pyramid,
        &q_fused_coarse,
        &slope_p90_coarse,
        &BasinConfig {
            tendency: params.basin_tendency,
            min_area_m2: params.basin_min_area_m2,
        },
    )?;
    // 原生脊屏障(粗脊上采样)
    let ridge_native: Vec<bool> = (0..nn)
        .map(|i| {
            let sx = (((i % native_shape.width) as f64 * native_shape.resolution_m
                / resolved.coarse_res_m) as usize)
                .min(cw - 1);
            let sy = (((i / native_shape.width) as f64 * native_shape.resolution_m
                / resolved.coarse_res_m) as usize)
                .min(ch - 1);
            units.ridge_mask[sy * cw + sx]
        })
        .collect();
    let basin_native = crate::basin::reconstruct_basin_native(
        &basin,
        hydro.shape,
        &fused.q_fused,
        &fine,
        &ridge_native,
        &prepared.valid,
        native_shape,
    )?;
    stage_times.push(("盆地".into(), t0.elapsed().as_secs_f32()));
    t0 = std::time::Instant::now();

    // ---- 9 原生编码组合 + 最小对象 + 中位分隔 ----
    say(80.0, "组合", "原生定码 + 边界细化...")?;
    let mut terrain_native: Vec<u8> = (0..nn)
        .map(|i| {
            if !prepared.valid[i] {
                0
            } else if basin_native[i] {
                1
            } else {
                let hill = prepared.raw[i] < params.advanced.hill_elevation_max_m;
                match fused.raw[i] {
                    SlopePosition::Upper => {
                        if hill {
                            3
                        } else {
                            6
                        }
                    }
                    SlopePosition::Middle => {
                        if hill {
                            4
                        } else {
                            7
                        }
                    }
                    SlopePosition::Lower => {
                        if hill {
                            5
                        } else {
                            8
                        }
                    }
                }
            }
        })
        .collect();
    // 原生山体单元(粗单元最近邻上采样)与突出度
    let unit_native: Vec<u32> = (0..nn)
        .map(|i| {
            let sx = (((i % native_shape.width) as f64 * native_shape.resolution_m
                / resolved.coarse_res_m) as usize)
                .min(cw - 1);
            let sy = (((i / native_shape.width) as f64 * native_shape.resolution_m
                / resolved.coarse_res_m) as usize)
                .min(ch - 1);
            units.unit_id[sy * cw + sx]
        })
        .collect();
    let barrier_native: Vec<bool> = (0..nn)
        .map(|i| !prepared.valid[i] || basin_native[i] || ridge_native[i])
        .collect();
    // 粗突出度上采样(粗层 0, 峰种 8m 近似)——细对象突出度由 NTPI 幅值代理
    let prominence_native: Vec<f32> = fine
        .normalized_tpi
        .iter()
        .map(|&t| if t.is_finite() { t.abs() * 10.0 } else { 0.0 })
        .collect();
    let _refine = crate::postprocess::refine_native_positions(
        &mut terrain_native,
        &fused.confidence,
        &fused,
        &fine,
        &prepared.raw,
        &prominence_native,
        &unit_native,
        &barrier_native,
        &prepared.valid,
        native_shape,
    )?;
    // 单元内 5x5 众数三轮(设计 6.4: 后处理限同一细分坡面单元;
    // 消除 q/NTPI 边界抖动造成的原生中/下椒盐)。行并行 + 单缓冲
    {
        use rayon::prelude::*;
        let nw2 = native_shape.width;
        let nh2 = native_shape.height;
        let mut buf = vec![0u8; nn];
        for _pass in 0..2 {
            buf.copy_from_slice(&terrain_native);
            let src = &buf;
            terrain_native
                .par_chunks_mut(nw2)
                .enumerate()
                .skip(2)
                .take(nh2 - 4)
                .for_each(|(y, row)| {
                    for (x, cell) in row.iter_mut().enumerate().skip(1).take(nw2 - 2) {
                        let i = y * nw2 + x;
                        if !prepared.valid[i] || basin_native[i] {
                            continue;
                        }
                        let on_barrier = ridge_native[i];
                        let mut cnt = [0u16; 256];
                        let u0 = unit_native[i];
                        for dy in -1i64..=1 {
                            for dx in -1i64..=1 {
                                let ny = y as i64 + dy;
                                let nx = x as i64 + dx;
                                if ny < 0 || nx < 0 || ny >= nh2 as i64 || nx >= nw2 as i64 {
                                    continue;
                                }
                                let j = ny as usize * nw2 + nx as usize;
                                if prepared.valid[j]
                                    && !basin_native[j]
                                    && (on_barrier || unit_native[j] == u0)
                                {
                                    cnt[src[j] as usize] += 1;
                                }
                            }
                        }
                        if let Some(best) = (3u8..=8)
                            .filter(|&c| matches!(c, 3..=8))
                            .max_by_key(|&c| (cnt[c as usize], c))
                        {
                            if cnt[best as usize] >= 5 {
                                *cell = best;
                            }
                        }
                    }
                });
        }
    }
    let mono_fixed = crate::postprocess::native_monotonic_correction(
        &mut terrain_native,
        &fused,
        &prepared.raw,
        &basin_native,
        &prepared.valid,
        native_shape,
    );
    let _ = mono_fixed;
    // 亚类(原生高程)
    let mut subclass_native: Vec<u8> = vec![0u8; nn];
    for i in 0..nn {
        if !prepared.valid[i] {
            continue;
        }
        if basin_native[i] {
            subclass_native[i] = 7;
        } else if prepared.raw[i] < params.advanced.hill_elevation_max_m {
            // 高丘细分: 粗特征起伏 >=200m
            let sx = (((i % native_shape.width) as f64 * native_shape.resolution_m
                / resolved.coarse_res_m) as usize)
                .min(cw - 1);
            let sy = (((i / native_shape.width) as f64 * native_shape.resolution_m
                / resolved.coarse_res_m) as usize)
                .min(ch - 1);
            subclass_native[i] =
                if pyramid.characteristic_relief_m[sy * cw + sx] >= 200.0 { 2 } else { 1 };
        } else if prepared.raw[i] < 1000.0 {
            subclass_native[i] = 3;
        } else if prepared.raw[i] < 3500.0 {
            subclass_native[i] = 4;
        } else if prepared.raw[i] < 5000.0 {
            subclass_native[i] = 5;
        } else {
            subclass_native[i] = 6;
        }
    }
    let confidence_native: Vec<f32> = fused.confidence.clone();
    stage_times.push(("组合与细化".into(), t0.elapsed().as_secs_f32()));
    t0 = std::time::Instant::now();

    // ---- 统计 ----
    let mut stats: Vec<(u8, f64)> = vec![(0, 0.0); 9];
    for &c in &terrain_native {
        stats[c as usize].0 = c;
        stats[c as usize].1 += 1.0;
    }
    let code2 = stats[2].1 as usize;
    // 上/下直接接触统计(报告)
    let contact_count = count_upper_lower_contacts(&terrain_native, &prepared.valid, native_shape);
    // 低置信比例
    let low_conf_pct = {
        let lc = (0..nn)
            .filter(|&i| prepared.valid[i] && fused.confidence[i] < 0.35)
            .count();
        100.0 * lc as f64 / nn as f64
    };
    stage_times.push(("统计".into(), t0.elapsed().as_secs_f32()));

    // ---- 诊断 ----
    let raw_native: Vec<u8> = (0..nn)
        .map(|i| {
            if !prepared.valid[i] {
                0
            } else {
                match fused.raw[i] {
                    SlopePosition::Upper => 3,
                    SlopePosition::Middle => 4,
                    SlopePosition::Lower => 5,
                }
            }
        })
        .collect();
    // 大场释放(报告/统计已提取)
    drop(q_hydro_native);
    drop(q_unit_native);
    let fine_ntpi_diag = fine.normalized_tpi.clone();
    let fine_qf_diag = fused.q_fused.clone();
    let diagnostics = DiagnosticLayers {
        coarse: CoarseDiagnosticLayers {
            hydro_conditioning_depth: hydro.conditioning_depth.clone(),
            stream_level: hydro.stream_level.clone(),
            stream_reach: hydro.reaches.contributing_reach_id.clone(),
            ridge_mask: ridges.mask.iter().map(|&b| b as u8).collect(),
            slope_unit: units.unit_id.clone(),
            adaptive_peak_seed: units.peak_seed.iter().map(|&b| b as u8).collect(),
            mountain_unit: units.mountain_unit_id.clone(),
            adaptive_scale_m: geom.adaptive_scale_m.clone(),
            hand_m: geom.hand_m.clone(),
            q_hydro: q_hydro_smooth.clone(),
            q_unit: geom.q_unit.clone(),
            basin_closed_candidate: basin.closed_candidate.iter().map(|&b| b as u8).collect(),
            basin_open_valley_candidate: basin
                .open_valley_candidate
                .iter()
                .map(|&b| b as u8)
                .collect(),
            basin_object_id: basin.object_id.clone(),
        },
        native: NativeDiagnosticLayers {
            normalized_tpi_fine: fine_ntpi_diag,
            q_fused: fine_qf_diag,
            slope_position_native_raw: raw_native,
            basin_mask: basin_native.iter().map(|&b| b as u8).collect(),
        },
    };
    say(88.0, "完成", "原生成果就绪")?;

    let mut coarse_meta = demo_meta(hydro.shape)?;
    coarse_meta.geo_keys = prepared.meta.geo_keys.clone();
    coarse_meta.geo_ascii = prepared.meta.geo_ascii.clone();
    coarse_meta.pixel_scale = [resolved.coarse_res_m, resolved.coarse_res_m, 0.0];
    coarse_meta.tiepoint = {
        let mut t = prepared.meta.tiepoint;
        t[3] += resolved.coarse_res_m / 2.0;
        t[4] -= resolved.coarse_res_m / 2.0;
        t
    };

    let report = build_report(
        &resolved,
        &scales,
        &stats,
        native_shape,
        &basin,
        low_conf_pct,
        contact_count,
        &stage_times,
        code2,
        hydro.reaches.reach_count,
        units.unit_id.iter().copied().max().unwrap_or(0),
    );
    Ok(ArrayOutputs {
        terrain: terrain_native,
        geomorph_subclass: subclass_native,
        confidence: confidence_native,
        diagnostics,
        stats,
        report,
        native_shape,
        coarse_shape: hydro.shape,
        coarse_meta,
    })
}

/// 非屏障上/下四邻接计数(报告用)
fn count_upper_lower_contacts(terrain: &[u8], valid: &[bool], shape: RasterShape) -> usize {
    let w = shape.width;
    let h = shape.height;
    let is_upper = |c: u8| matches!(c, 3 | 6);
    let is_lower = |c: u8| matches!(c, 5 | 8);
    let mut cnt = 0usize;
    for y in 0..h {
        for x in 0..w {
            let i = y * w + x;
            if !valid[i] {
                continue;
            }
            if x + 1 < w && valid[i + 1] {
                let (a, b) = (terrain[i], terrain[i + 1]);
                if (is_upper(a) && is_lower(b)) || (is_lower(a) && is_upper(b)) {
                    cnt += 1;
                }
            }
            if y + 1 < h && valid[i + w] {
                let (a, b) = (terrain[i], terrain[i + w]);
                if (is_upper(a) && is_lower(b)) || (is_lower(a) && is_upper(b)) {
                    cnt += 1;
                }
            }
        }
    }
    cnt
}
/// 便捷构造内存场景元数据(测试入口)
fn demo_meta(shape: RasterShape) -> Result<GeoMeta> {
    let mut m = GeoMeta::from_origin(
        shape.width as u32,
        shape.height as u32,
        500_000.0,
        3_000_000.0,
        shape.resolution_m,
    );
    m.geo_keys = vec![1, 1, 0, 2, 1024, 0, 1, 1, 3076, 0, 1, 9001];
    m.nodata = Some(-9999.0);
    Ok(m)
}

/// 粗层 valid-aware 均值(与 hydro 网格一致)
/// 原生 Horn 坡度按粗层块聚合 P90(开放分支坡度判据)
fn coarse_slope_p90(
    _coarse: &[f32],
    _coarse_valid: &[bool],
    prepared: &PreparedDem,
    cshape: RasterShape,
    coarse_res_m: f64,
) -> Vec<f32> {
    let native = prepared.shape;
    let (w, h, res) = (native.width, native.height, native.resolution_m);
        let slope = crate::terrain::slope_horn_degrees(&prepared.raw, w, h, res);
        let cw = cshape.width;
    let ch = cshape.height;
    let mut out = vec![0f32; cw * ch];
    let edge = |i: usize, total: usize| -> (usize, usize) {
        let s = ((i as f64 * coarse_res_m / res).round() as usize).min(total);
        let e = (((i + 1) as f64 * coarse_res_m / res).round() as usize)
            .min(total)
            .max(s + 1)
            .min(total.max(s));
        (s, e.min(total))
    };
    use rayon::prelude::*;
    out.par_chunks_mut(cw).enumerate().for_each(|(cy, row)| {
        let (y0, y1) = edge(cy, h);
        for (cx, o) in row.iter_mut().enumerate() {
            let (x0, x1) = edge(cx, w);
            // 栈上收集(避免每粗像元堆分配; 25m 块至多 ~25 值)
            let mut buf = [0f32; 64];
            let mut m = 0usize;
            for y in y0..y1 {
                for x in x0..x1 {
                    let i = y * w + x;
                    if prepared.valid[i] && slope[i].is_finite() && m < 64 {
                        buf[m] = slope[i];
                        m += 1;
                    }
                }
            }
            if m == 0 {
                *o = f32::INFINITY;
            } else {
                buf[..m].sort_by(|a, b| a.partial_cmp(b).unwrap());
                *o = buf[(m as f32 * 0.90) as usize % m];
            }
        }
    });
    out
}

fn coarse_average(
    prepared: &PreparedDem,
    coarse_res_m: f64,
    cw: usize,
    ch: usize,
) -> (Vec<f32>, Vec<bool>) {
    let native = prepared.shape;
    let edge = |i: usize, total: usize| -> (usize, usize) {
        let s = ((i as f64 * coarse_res_m / native.resolution_m).round() as usize).min(total);
        let e = (((i + 1) as f64 * coarse_res_m / native.resolution_m).round() as usize)
            .min(total)
            .max(s + 1)
            .min(total.max(s));
        (s, e.min(total))
    };
    let mut out = vec![0f32; cw * ch];
    let mut outv = vec![false; cw * ch];
    for ty in 0..ch {
        let (y0, y1) = edge(ty, native.height);
        for tx in 0..cw {
            let (x0, x1) = edge(tx, native.width);
            let (mut sum, mut c) = (0f64, 0u32);
            for y in y0..y1 {
                for x in x0..x1 {
                    let i = y * native.width + x;
                    if prepared.valid[i] {
                        sum += prepared.raw[i] as f64;
                        c += 1;
                    }
                }
            }
            if c > 0 {
                out[ty * cw + tx] = (sum / c as f64) as f32;
                outv[ty * cw + tx] = true;
            }
        }
    }
    (out, outv)
}

/// 高丘细分: <500m 且特征起伏 >=200m -> 高丘(亚类 2)
/// 类别最近邻上采样
/// 双线性上采样(连续诊断层)
fn upsample(src: &[f32], sw: usize, sh: usize, src_res: f64, dst_w: usize, dst_h: usize, dst_res: f64) -> Vec<f32> {
    let mut dst = vec![f32::NAN; dst_w * dst_h];
    dst.par_chunks_mut(dst_w).enumerate().for_each(|(y, row)| {
        let gy = (y as f64 + 0.5) * dst_res / src_res - 0.5;
        let y0f = gy.floor();
        let fy = (gy - y0f) as f32;
        let y0 = (y0f.max(0.0) as usize).min(sh - 1);
        let y1 = (y0 + 1).min(sh - 1);
        for (x, out) in row.iter_mut().enumerate() {
            let gx = (x as f64 + 0.5) * dst_res / src_res - 0.5;
            let x0f = gx.floor();
            let fx = (gx - x0f) as f32;
            let x0 = (x0f.max(0.0) as usize).min(sw - 1);
            let x1 = (x0 + 1).min(sw - 1);
            let v00 = src[y0 * sw + x0];
            let v01 = src[y0 * sw + x1];
            let v10 = src[y1 * sw + x0];
            let v11 = src[y1 * sw + x1];
            *out = v00 * (1.0 - fx) * (1.0 - fy)
                + v01 * fx * (1.0 - fy)
                + v10 * fx * fy * 0.0
                + v10 * fx * fy
                + v11 * fx * fy;
        }
    });
    dst
}

/// 生成 class_report 文本
#[allow(clippy::too_many_arguments)]
fn build_report(
    resolved: &ResolvedParams,
    scales: &[f64],
    stats: &[(u8, f64)],
    shape: RasterShape,
    basin: &BasinResult,
    low_conf_pct: f64,
    contact_count: usize,
    stage_times: &[(String, f32)],
    code2: usize,
    reach_count: u32,
    unit_count: u32,
) -> String {
    let names = [
        (0u8, "NoData"),
        (1, "山间/宽谷盆地"),
        (2, "保留码(不得出现)"),
        (3, "丘陵上部"),
        (4, "丘陵中部"),
        (5, "丘陵下部"),
        (6, "山地坡上"),
        (7, "山地坡中"),
        (8, "山地坡下"),
    ];
    let cell_km2 = shape.resolution_m * shape.resolution_m / 1e6;
    let mut out = String::new();
    out.push_str("自适应地形部位划分报告\n==============================================\n");
    out.push_str(&format!(
        "网格: {}x{} @ {} m\n粗层分辨率: {} m | 尺度族: {:?} m | 分带边长: {}\n\n",
        shape.width, shape.height, shape.resolution_m, resolved.coarse_res_m, scales, resolved.tile_edge
    ));
    out.push_str("类别统计 (编码 名称 像元数 面积km² 占比%):\n");
    let valid_total: f64 = stats.iter().filter(|s| s.0 != 0).map(|s| s.1).sum();
    for (code, name) in names {
        let cnt = stats[code as usize].1;
        let pct = if valid_total > 0.0 { 100.0 * cnt / valid_total } else { 0.0 };
        out.push_str(&format!(
            "  {} {:<12} {:>12.0} {:>10.2} {:>6.2}\n",
            code,
            name,
            cnt,
            cnt * cell_km2,
            pct
        ));
    }
    out.push_str(&format!(
        "\n编码 2 为保留码, 生成计数必须为 0 (实际 {code2})\n"
    ));
    out.push_str(&format!(
        "河段 reach 数: {}
山体单元数: {}
盆地对象: {} 个, 接受 {} 个(闭合 {}, 开放宽谷 {})
低置信像元: {:.2}%
非屏障上/下直接接触: {}

盆地对象明细(id 分支 面积 宽度 中宽 内起伏 围限 接受 拒绝原因):
",
        reach_count,
        unit_count,
        basin.objects.len(),
        basin.objects.iter().filter(|o| o.accepted).count(),
        basin.objects.iter().filter(|o| o.accepted && o.branch == crate::basin::BasinBranch::Closed).count(),
        basin.objects.iter().filter(|o| o.accepted && o.branch == crate::basin::BasinBranch::OpenValley).count(),
        low_conf_pct,
        contact_count
    ));
    for o in &basin.objects {
        let mut reasons = Vec::new();
        if o.rejection_flags & crate::basin::REJECT_AREA != 0 { reasons.push("AREA"); }
        if o.rejection_flags & crate::basin::REJECT_WIDTH != 0 { reasons.push("WIDTH"); }
        if o.rejection_flags & crate::basin::REJECT_INNER_RELIEF != 0 { reasons.push("INNER_RELIEF"); }
        if o.rejection_flags & crate::basin::REJECT_ENCLOSURE != 0 { reasons.push("ENCLOSURE"); }
        if o.rejection_flags & crate::basin::REJECT_HYDROLOGY != 0 { reasons.push("HYDROLOGY"); }
        if o.rejection_flags & crate::basin::REJECT_PERSISTENCE != 0 { reasons.push("PERSISTENCE"); }
        if o.rejection_flags & crate::basin::REJECT_NO_CORE != 0 { reasons.push("NO_CORE"); }
        let branch = match o.branch {
            crate::basin::BasinBranch::Closed => "Closed",
            crate::basin::BasinBranch::OpenValley => "OpenValley",
        };
        out.push_str(&format!(
            "  {} {} {:>10.0}m2 {:>6.0}m {:>6.0}m {:>5.1}m {:>6.1}m {} reject={}
",
            o.id, branch, o.area_m2, o.max_width_m, o.median_width_m,
            o.inner_relief_m, o.surround_rise_m, o.accepted,
            if reasons.is_empty() { "NONE".to_string() } else { reasons.join("|") }
        ));
    }
    out.push_str("
阶段耗时:
");
    for (name, t) in stage_times {
        out.push_str(&format!("  {name}: {t:.1}s
"));
    }
    out
}

/// 文件级编排(桌面应用入口)
pub fn run(
    params: &Params,
    progress: &dyn Fn(&Progress) -> bool,
    cancelled: &AtomicBool,
) -> Result<Outputs> {
    check(cancelled)?;
    let (values, meta) = geotiff::read_f32(&params.dem_path)?;
    let prepared = prepare_input(Path::new(&params.dem_path), &InputConfig::default())?;
    let shape = prepared.shape;
    drop(values);
    let meta5 = meta.clone();
    let out = run_arrays(
        &prepared.raw,
        &prepared.valid,
        shape,
        params,
        cancelled,
        progress,
    )?;
    // 统计为面积 km²(桌面契约)
    let cell_km2 = shape.resolution_m * shape.resolution_m / 1e6;
    let stats: Vec<(u8, f64)> = out
        .stats
        .iter()
        .map(|(c, n)| (*c, n * cell_km2))
        .collect();
    // 写出
    let out_dir = Path::new(&params.out_dir);
    std::fs::create_dir_all(out_dir)?;
    let cmap = classification_cmap();
    geotiff::write_u8_cmap(out_dir.join("terrain_position.tif"), &meta5, &out.terrain, &cmap)?;
    geotiff::write_u8_cmap(out_dir.join("geomorph_subclass.tif"), &meta5, &out.geomorph_subclass, &cmap)?;
    let mut conf_meta = meta5.clone();
    conf_meta.nodata = Some(f32::NAN);
    geotiff::write_f32(out_dir.join("terrain_confidence.tif"), &conf_meta, &out.confidence)?;
    std::fs::write(out_dir.join("class_report.txt"), &out.report)?;
    if params.write_diagnostics {
        let d = out_dir.join("diagnostics");
        std::fs::create_dir_all(&d)?;
        let dg = &out.diagnostics;
        let dc = &dg.coarse;
        let dn = &dg.native;
        let cmeta = &out.coarse_meta;
        let nmeta = &meta5;
        geotiff::write_f32(d.join("hydro_conditioning_depth.tif"), cmeta, &dc.hydro_conditioning_depth)?;
        geotiff::write_u8_cmap(d.join("stream_level.tif"), cmeta, &dc.stream_level, &cmap)?;
        geotiff::write_u8_cmap(d.join("ridge_mask.tif"), cmeta, &dc.ridge_mask, &cmap)?;
        geotiff::write_u32(d.join("slope_unit.tif"), cmeta, &dc.slope_unit)?;
        geotiff::write_f32(d.join("adaptive_scale_m.tif"), cmeta, &dc.adaptive_scale_m)?;
        geotiff::write_f32(d.join("hand_m.tif"), cmeta, &dc.hand_m)?;
        geotiff::write_f32(d.join("relative_position.tif"), nmeta, &dn.q_fused)?;
        geotiff::write_u8_cmap(d.join("slope_position_native_raw.tif"), nmeta, &dn.slope_position_native_raw, &cmap)?;
        geotiff::write_u8_cmap(d.join("basin_candidate.tif"), cmeta, &dc.basin_closed_candidate, &cmap)?;
        geotiff::write_u32(d.join("basin_object_id.tif"), cmeta, &dc.basin_object_id)?;
        geotiff::write_u8_cmap(d.join("basin_mask.tif"), nmeta, &dn.basin_mask, &cmap)?;
        geotiff::write_u32(d.join("stream_reach.tif"), cmeta, &dc.stream_reach)?;
        geotiff::write_u8_cmap(d.join("adaptive_peak_seed.tif"), cmeta, &dc.adaptive_peak_seed, &cmap)?;
        geotiff::write_u32(d.join("mountain_unit.tif"), cmeta, &dc.mountain_unit)?;
        geotiff::write_f32(d.join("q_hydro.tif"), cmeta, &dc.q_hydro)?;
        geotiff::write_f32(d.join("q_unit.tif"), cmeta, &dc.q_unit)?;
        geotiff::write_f32(d.join("normalized_tpi_fine.tif"), nmeta, &dn.normalized_tpi_fine)?;
        geotiff::write_f32(d.join("q_fused.tif"), nmeta, &dn.q_fused)?;
        geotiff::write_u8_cmap(d.join("basin_closed_candidate.tif"), cmeta, &dc.basin_closed_candidate, &cmap)?;
        geotiff::write_u8_cmap(d.join("basin_open_valley_candidate.tif"), cmeta, &dc.basin_open_valley_candidate, &cmap)?;
    }
    Ok(Outputs {
        terrain: out.terrain,
        subclass: out.geomorph_subclass,
        confidence: out.confidence,
        meta5,
        report: out.report,
        stats,
    })
}

/// 分类色表(0 透明黑; 其余按业务色带)
fn classification_cmap() -> [[u8; 3]; 256] {
    let mut cmap = [[0u8; 3]; 256];
    cmap[1] = [120, 190, 120]; // 盆地 绿
    cmap[3] = [215, 158, 158]; // 丘陵上 粉红
    cmap[4] = [230, 200, 140]; // 丘陵中 黄
    cmap[5] = [170, 220, 160]; // 丘陵下 浅绿
    cmap[6] = [168, 112, 72]; // 山地坡上 棕红
    cmap[7] = [222, 196, 120]; // 山地坡中 黄棕
    cmap[8] = [132, 168, 96]; // 山地坡下 绿
    cmap
}
