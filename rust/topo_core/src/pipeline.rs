//! 参数模型 + 全流程编排（Proto-B v2 西南区 8 类地形部位划分管线）。
//!
//! 严格对齐 `cultivated-land-evaluation/src/preparation/terrain_position.py`：
//! 0=NoData 保留, 1=山间盆地, 2=宽谷盆地, 3=丘陵下部, 4=丘陵中部, 5=丘陵上部,
//! 6=山地坡下, 7=山地坡中, 8=山地坡上。

use crate::error::{CoreError, Result};
use crate::geotiff::{self, GeoMeta};
use crate::input::{validate_meta, RasterShape};
use crate::proto_b_v2::{
    self, classification_cmap, compute_geomorph_subclass, compute_pixel_confidence,
    compute_proto_b_v2_grid, compute_raster_report, format_text_report, ProtoBParams,
    ProtoBRasterReport,
};
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};

/// 保留旧模块（`basin.rs`）编译所需的枚举定义。
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum BasinTendency {
    Strict,
    Standard,
    Loose,
}

/// 运行参数（全部物理单位，对齐 `Proto-B v2` 官方口径）
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Params {
    pub dem_path: String,
    pub out_dir: String,
    /// 西南区官方丘山海拔分界（m，默认 500.0）
    pub hill_elev_max_m: f64,
    /// <500 m 但 1 km 起伏 > 此阈值的深切峡谷归山地（m，默认 500.0）
    pub hill_relief_max_m: f64,
    /// 盆地最小面积（ha，默认 33.3 ≈ 500 亩贵州坝区口径）
    pub basin_min_ha: f64,
    /// 盆地最小内切全宽（m，默认 150.0）
    pub basin_min_width_m: f64,
    /// 图斑级盆地核心坡度守卫上限（°，默认 6.0）
    pub basin_slope_guard_deg: f64,
    /// 盆底平坦坡度上限（°，默认 6.0）
    pub basin_floor_slope_deg: f64,
    /// 单方位外环 P90 围限抬升门槛（m，默认 50.0）
    pub basin_rim_rise_m: f64,
    /// 去趋势后盆底内部起伏上限（m，默认 20.0）
    pub basin_max_inner_relief_m: f64,
    /// 宽谷盆地最小谷底全宽（m，默认 300.0）
    pub wide_valley_min_width_m: f64,
    /// 是否输出中间物理场诊断栅格（`diagnostics/`）
    pub write_diagnostics: bool,
}

impl Default for Params {
    fn default() -> Self {
        let d = ProtoBParams::default();
        Self {
            dem_path: String::new(),
            out_dir: String::new(),
            hill_elev_max_m: d.hill_elev_max_m,
            hill_relief_max_m: d.hill_relief_max_m,
            basin_min_ha: d.basin_min_ha,
            basin_min_width_m: d.basin_min_width_m,
            basin_slope_guard_deg: d.basin_slope_guard_deg,
            basin_floor_slope_deg: d.basin_floor_slope_deg,
            basin_rim_rise_m: d.basin_rim_rise_m,
            basin_max_inner_relief_m: d.basin_max_inner_relief_m,
            wide_valley_min_width_m: d.wide_valley_min_width_m,
            write_diagnostics: true,
        }
    }
}

impl Params {
    pub fn to_proto_b(&self) -> ProtoBParams {
        ProtoBParams {
            hill_elev_max_m: self.hill_elev_max_m,
            hill_relief_max_m: self.hill_relief_max_m,
            basin_min_ha: self.basin_min_ha,
            basin_min_width_m: self.basin_min_width_m,
            basin_slope_guard_deg: self.basin_slope_guard_deg,
            basin_floor_slope_deg: self.basin_floor_slope_deg,
            basin_rim_rise_m: self.basin_rim_rise_m,
            basin_max_inner_relief_m: self.basin_max_inner_relief_m,
            wide_valley_min_width_m: self.wide_valley_min_width_m,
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
    pub meta: GeoMeta,
    pub report: String,
    pub raster_report: ProtoBRasterReport,
    /// `(类编码 1..=8, 面积 km²)`
    pub stats: Vec<(u8, f64)>,
}

/// `Proto-B v2` 物理场诊断图层
#[derive(Debug, Clone, Default)]
pub struct DiagnosticLayers {
    pub h_rel: Vec<f32>,
    pub z_macro: Vec<f32>,
    pub rel_macro: Vec<f32>,
    pub tpi300: Vec<f32>,
    pub tpi1800: Vec<f32>,
    pub slope_smooth: Vec<f32>,
    pub basin_mask: Vec<u8>,
    pub fields_at_work_res: bool,
    pub work_shape: RasterShape,
}

/// 数组级管线输出（测试与编排共用）
pub struct ArrayOutputs {
    pub terrain: Vec<u8>,
    pub geomorph_subclass: Vec<u8>,
    pub confidence: Vec<f32>,
    pub diagnostics: DiagnosticLayers,
    /// `(类编码 0..=8, 像元数)`
    pub stats: Vec<(u8, f64)>,
    pub report: String,
    pub raster_report: ProtoBRasterReport,
    pub native_shape: RasterShape,
    pub work_shape: RasterShape,
}

fn check(cancelled: &AtomicBool) -> Result<()> {
    if cancelled.load(Ordering::Relaxed) {
        return Err(CoreError::Cancelled);
    }
    Ok(())
}

fn normalize_path_key(p: &Path) -> String {
    let abs = if p.is_absolute() {
        p.to_path_buf()
    } else {
        std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("."))
            .join(p)
    };
    let canon = std::fs::canonicalize(&abs).unwrap_or(abs);
    let s = canon.to_string_lossy().replace('/', "\\");
    if cfg!(windows) {
        s.to_lowercase()
    } else {
        s
    }
}

/// 写前硬门禁：禁止任何待写输出文件与输入 DEM 同路径或同文件别名碰撞。
pub fn assert_outputs_not_colliding_dem(dem_path: &Path, out_dir: &Path, write_diagnostics: bool) -> Result<()> {
    let dem_key = normalize_path_key(dem_path);
    let mut outs = vec![
        out_dir.join("terrain_position.tif"),
        out_dir.join("geomorph_subclass.tif"),
        out_dir.join("terrain_confidence.tif"),
        out_dir.join("class_report.txt"),
        out_dir.join("terrain_position_report.json"),
    ];
    if write_diagnostics {
        let d = out_dir.join("diagnostics");
        for name in [
            "h_rel.tif",
            "z_macro.tif",
            "rel_macro.tif",
            "tpi300.tif",
            "tpi1800.tif",
            "slope_smooth.tif",
            "basin_mask.tif",
        ] {
            outs.push(d.join(name));
        }
    }
    for out_p in outs {
        let out_key = normalize_path_key(&out_p);
        if out_key == dem_key {
            return Err(CoreError::Invalid(format!(
                "安全拦截：输出路径与输入 DEM 冲突，拒绝写入: {}",
                out_p.display()
            )));
        }
    }
    Ok(())
}

fn extract_crs_label(meta: &GeoMeta) -> String {
    // GeoKey 3072 = ProjectedCSTypeGeoKey
    if let Some(epsg) = meta.geo_key_u16(3072) {
        if epsg != 0 && epsg != 32767 {
            return format!("EPSG:{epsg}");
        }
    }
    if let Some(ascii) = &meta.geo_ascii {
        let first = ascii.split('|').next().unwrap_or("").trim();
        if !first.is_empty() {
            return first.to_string();
        }
    }
    "PROJECTED_METRE".to_string()
}

fn build_work_meta(meta: &GeoMeta, ww: usize, hw: usize, px: f64, py: f64) -> GeoMeta {
    let mut wm = meta.clone();
    wm.width = ww as u32;
    wm.height = hw as u32;
    wm.pixel_scale = [px, py, 0.0];
    wm.nodata = None;
    wm
}

/// 数组级端到端管线（测试入口与文件编排的共用主体）
pub fn run_arrays_for_test(
    dem: &[f32],
    valid: &[bool],
    shape: RasterShape,
    params: &Params,
) -> Result<ArrayOutputs> {
    let cancelled = AtomicBool::new(false);
    run_arrays(dem, valid, shape, params, &cancelled, &|_| true)
}

/// 数组级管线主体（`Proto-B v2`）
pub fn run_arrays(
    dem: &[f32],
    valid: &[bool],
    shape: RasterShape,
    params: &Params,
    cancelled: &AtomicBool,
    progress: &dyn Fn(&Progress) -> bool,
) -> Result<ArrayOutputs> {
    let pb = params.to_proto_b();
    pb.validate()?;
    let n = shape.width * shape.height;
    if dem.len() != n || valid.len() != n {
        return Err(CoreError::Invalid(format!(
            "输入数组长度与网格 {}x{} 不匹配 (dem={}, valid={})",
            shape.width,
            shape.height,
            dem.len(),
            valid.len()
        )));
    }
    let valid_cnt = valid.iter().filter(|&&b| b).count();
    if valid_cnt == 0 || (valid_cnt as f64) < 0.01 * n as f64 {
        return Err(CoreError::Invalid(format!(
            "DEM 有效像元比例过低: {:.2}% (要求 >= 1%)",
            100.0 * valid_cnt as f64 / n.max(1) as f64
        )));
    }
    let clean_valid: Vec<bool> = dem
        .iter()
        .zip(valid.iter())
        .map(|(&z, &v)| v && z.is_finite())
        .collect();
    let crs_str = "EPSG:4545";
    run_arrays_core(
        dem,
        &clean_valid,
        shape.height,
        shape.width,
        shape.resolution_m,
        shape.resolution_m,
        crs_str,
        params,
        cancelled,
        progress,
    )
}

#[allow(clippy::too_many_arguments)]
fn run_arrays_core(
    dem: &[f32],
    valid: &[bool],
    rows: usize,
    cols: usize,
    px: f64,
    py: f64,
    crs_str: &str,
    params: &Params,
    cancelled: &AtomicBool,
    progress: &dyn Fn(&Progress) -> bool,
) -> Result<ArrayOutputs> {
    let pb = params.to_proto_b();
    let say = |pct: f32, stage: &str, msg: &str, prev: &mut f32| -> bool {
        if cancelled.load(Ordering::Relaxed) {
            return false;
        }
        let p = pct.max(*prev);
        *prev = p;
        progress(&Progress {
            stage: stage.to_string(),
            pct: p,
            msg: msg.to_string(),
        })
    };
    let mut last_pct = 0.0f32;
    if !say(5.0, "输入", "校验 DEM 元数据与有效像元掩膜 ...", &mut last_pct) {
        return Err(CoreError::Cancelled);
    }

    let prev_base = last_pct;
    let grid = compute_proto_b_v2_grid(dem, valid, rows, cols, px, py, &pb, true, &|pct, msg| {
        let p = pct.max(prev_base);
        if cancelled.load(Ordering::Relaxed) {
            return false;
        }
        progress(&Progress {
            stage: "Proto-B v2".to_string(),
            pct: p,
            msg: msg.to_string(),
        })
    })?;
    last_pct = 75.0f32.max(last_pct);
    check(cancelled)?;

    if !say(82.0, "派生", "生成地貌亚类、像元置信度与统计报告 ...", &mut last_pct) {
        return Err(CoreError::Cancelled);
    }
    let subclass = compute_geomorph_subclass(
        dem,
        valid,
        &grid.class_grid,
        &grid.rel_macro,
        rows,
        cols,
        grid.work_width,
        grid.work_height,
        grid.work_factor,
        grid.fields_at_work_res,
        params.hill_elev_max_m as f32,
    );
    let confidence = compute_pixel_confidence(&grid, valid, rows, cols);
    let raster_report = compute_raster_report(&grid, rows, cols, px, py, crs_str, &pb);
    let report = format_text_report(&raster_report);

    let mut stats = vec![(0u8, 0.0f64); 9];
    for (c, slot) in stats.iter_mut().enumerate() {
        slot.0 = c as u8;
    }
    for &c in &grid.class_grid {
        if c <= 8 {
            stats[c as usize].1 += 1.0;
        }
    }

    let basin_mask: Vec<u8> = grid
        .class_grid
        .iter()
        .map(|&c| if c == 1 || c == 2 { c } else { 0 })
        .collect();
    let native_shape = RasterShape {
        width: cols,
        height: rows,
        resolution_m: (px * py).sqrt(),
    };
    let work_shape = RasterShape {
        width: grid.work_width,
        height: grid.work_height,
        resolution_m: grid.work_res_m,
    };

    Ok(ArrayOutputs {
        terrain: grid.class_grid,
        geomorph_subclass: subclass,
        confidence,
        diagnostics: DiagnosticLayers {
            h_rel: grid.h_rel,
            z_macro: grid.z_macro,
            rel_macro: grid.rel_macro,
            tpi300: grid.tpi300,
            tpi1800: grid.tpi1800,
            slope_smooth: grid.slope_smooth,
            basin_mask,
            fields_at_work_res: grid.fields_at_work_res,
            work_shape,
        },
        stats,
        report,
        raster_report,
        native_shape,
        work_shape,
    })
}

/// 文件级编排（桌面应用与 CLI 入口）：单次读取 DEM + 写前防碰撞门禁 + 完整透传 GeoTIFF 标签。
pub fn run(
    params: &Params,
    progress: &dyn Fn(&Progress) -> bool,
    cancelled: &AtomicBool,
) -> Result<Outputs> {
    check(cancelled)?;
    params.to_proto_b().validate()?;

    let dem_path = Path::new(&params.dem_path);
    let out_dir = Path::new(&params.out_dir);
    if !dem_path.is_file() {
        return Err(CoreError::Invalid(format!(
            "输入 DEM 文件不存在: {}",
            dem_path.display()
        )));
    }
    assert_outputs_not_colliding_dem(dem_path, out_dir, params.write_diagnostics)?;

    let (values, meta) = geotiff::read_f32(dem_path)?;
    let shape = validate_meta(&meta)?;
    let rows = shape.height;
    let cols = shape.width;
    let px = meta.pixel_scale[0];
    let py = meta.pixel_scale[1];
    let n = rows * cols;
    if values.len() != n {
        return Err(CoreError::Invalid(format!(
            "DEM 像元数不匹配: 元数据 {n} vs 数据 {}",
            values.len()
        )));
    }

    let valid: Vec<bool> = match meta.nodata {
        Some(nd) if nd.is_finite() => values.iter().map(|&v| v.is_finite() && v != nd).collect(),
        _ => values.iter().map(|&v| v.is_finite()).collect(),
    };
    let valid_cnt = valid.iter().filter(|&&b| b).count();
    if valid_cnt == 0 || (valid_cnt as f64) < 0.01 * n as f64 {
        return Err(CoreError::Invalid(format!(
            "DEM 有效像元比例过低: {:.2}% (要求 >= 1%)",
            100.0 * valid_cnt as f64 / n.max(1) as f64
        )));
    }

    let crs_str = extract_crs_label(&meta);
    let arr_out = run_arrays_core(
        &values, &valid, rows, cols, px, py, &crs_str, params, cancelled, progress,
    )?;
    drop(values);
    drop(valid);

    let cell_km2 = (px * py) / 1_000_000.0;
    let stats: Vec<(u8, f64)> = (1u8..=8)
        .map(|c| (c, arr_out.stats[c as usize].1 * cell_km2))
        .collect();

    if !progress(&Progress {
        stage: "写出".to_string(),
        pct: 90.0,
        msg: "写出 8 类地形部位 GeoTIFF 与统计报告 ...".to_string(),
    }) {
        return Err(CoreError::Cancelled);
    }

    std::fs::create_dir_all(out_dir)?;
    let cmap = classification_cmap();
    let mut cls_meta = meta.clone();
    cls_meta.nodata = Some(0.0);
    geotiff::write_u8_cmap(
        out_dir.join("terrain_position.tif"),
        &cls_meta,
        &arr_out.terrain,
        &cmap,
    )?;
    geotiff::write_u8_cmap(
        out_dir.join("geomorph_subclass.tif"),
        &cls_meta,
        &arr_out.geomorph_subclass,
        &subclass_cmap(),
    )?;
    let mut conf_meta = meta.clone();
    conf_meta.nodata = Some(f32::NAN);
    geotiff::write_f32(
        out_dir.join("terrain_confidence.tif"),
        &conf_meta,
        &arr_out.confidence,
    )?;
    std::fs::write(out_dir.join("class_report.txt"), &arr_out.report)?;
    let json_text = serde_json::to_string_pretty(&arr_out.raster_report)
        .map_err(|e| CoreError::Invalid(format!("序列化统计报告失败: {e}")))?;
    std::fs::write(out_dir.join("terrain_position_report.json"), json_text)?;

    if params.write_diagnostics {
        let d = out_dir.join("diagnostics");
        std::fs::create_dir_all(&d)?;
        let dg = &arr_out.diagnostics;
        let fmeta = if dg.fields_at_work_res {
            let wf = (cols as f64 / dg.work_shape.width.max(1) as f64) * px;
            let hf = (rows as f64 / dg.work_shape.height.max(1) as f64) * py;
            build_work_meta(&meta, dg.work_shape.width, dg.work_shape.height, wf, hf)
        } else {
            let mut m = meta.clone();
            m.nodata = None;
            m
        };
        geotiff::write_f32(d.join("h_rel.tif"), &fmeta, &dg.h_rel)?;
        geotiff::write_f32(d.join("z_macro.tif"), &fmeta, &dg.z_macro)?;
        geotiff::write_f32(d.join("rel_macro.tif"), &fmeta, &dg.rel_macro)?;
        geotiff::write_f32(d.join("tpi300.tif"), &fmeta, &dg.tpi300)?;
        geotiff::write_f32(d.join("tpi1800.tif"), &fmeta, &dg.tpi1800)?;
        geotiff::write_f32(d.join("slope_smooth.tif"), &fmeta, &dg.slope_smooth)?;
        geotiff::write_u8_cmap(d.join("basin_mask.tif"), &cls_meta, &dg.basin_mask, &cmap)?;
    }

    let _ = progress(&Progress {
        stage: "完成".to_string(),
        pct: 100.0,
        msg: format!(
            "Proto-B v2 划分完成（有效像元 {}，斑块 {}）",
            arr_out.raster_report.total_valid_px, arr_out.raster_report.total_patches
        ),
    });

    // 保留 `proto_b_v2` 公开导出引用避免未使用提示
    let _ = proto_b_v2::CLASS_NAMES;

    Ok(Outputs {
        terrain: arr_out.terrain,
        subclass: arr_out.geomorph_subclass,
        confidence: arr_out.confidence,
        meta: cls_meta,
        report: arr_out.report,
        raster_report: arr_out.raster_report,
        stats,
    })
}

fn subclass_cmap() -> [[u8; 3]; 256] {
    let mut cmap = [[0u8; 3]; 256];
    cmap[1] = [180, 230, 150]; // 低丘
    cmap[2] = [110, 195, 110]; // 高丘
    cmap[3] = [250, 225, 130]; // 低山
    cmap[4] = [235, 170, 90];  // 中山
    cmap[5] = [205, 110, 75];  // 高山
    cmap[6] = [150, 65, 60];   // 极高山
    cmap[7] = [85, 185, 235];  // 盆地
    cmap
}
