//! 盆地对象识别: 低平候选 -> 宽度核心 -> 对象检验 -> 受约束边界重建。
//!
//! 候选判据全部使用米制阈值并在所属模块边界一次换算; 对象接受采用
//! 面积/宽度/内起伏/围限/水文连通/多尺度保持多重判据; 通过对象仅从
//! 宽度核心在原候选域内重建完整边界, 不输出纯腐蚀核心。

use crate::distance::edt_with_index;
use crate::error::{CoreError, Result};
use crate::hydro::HydroModel;
use crate::input::RasterShape;
use crate::pipeline::BasinTendency;
use crate::scale::ScalePyramid;
use crate::slope_unit::{SlopeGeometry, SlopeUnits};

/// 盆地识别配置
#[derive(Debug, Clone)]
pub struct BasinConfig {
    pub tendency: BasinTendency,
    pub min_area_m2: f64,
}

/// 盆地分支: 闭合山间盆地 / 开放宽谷冲积平地
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BasinBranch {
    Closed,
    OpenValley,
}

pub const REJECT_AREA: u16 = 1 << 0;
pub const REJECT_WIDTH: u16 = 1 << 1;
pub const REJECT_INNER_RELIEF: u16 = 1 << 2;
pub const REJECT_ENCLOSURE: u16 = 1 << 3;
pub const REJECT_HYDROLOGY: u16 = 1 << 4;
pub const REJECT_PERSISTENCE: u16 = 1 << 5;
pub const REJECT_NO_CORE: u16 = 1 << 6;

/// 单个盆地对象诊断特征
#[derive(Debug, Clone)]
pub struct BasinObject {
    pub id: u32,
    pub area_m2: f64,
    pub max_width_m: f32,
    pub median_width_m: f32,
    pub inner_relief_m: f32,
    pub surround_rise_m: f32,
    pub stream_connected: bool,
    pub closed_depression: bool,
    pub branch: BasinBranch,
    pub rejection_flags: u16,
    pub accepted: bool,
}

/// 盆地识别产品: 候选/核心/重建掩膜与对象表
#[derive(Debug, Clone, Default)]
pub struct BasinResult {
    pub candidate: Vec<bool>,
    pub core: Vec<bool>,
    pub mask: Vec<bool>,
    pub objects: Vec<BasinObject>,
    /// 空间连通对象标签(8 连通组件 id; 与 subcatchment 无关)
    pub object_id: Vec<u32>,
    /// 闭合分支候选
    pub closed_candidate: Vec<bool>,
    /// 开放宽谷分支候选
    pub open_valley_candidate: Vec<bool>,
}

/// 亚类坡度上限(低丘/高丘/低山/中山/高山/极高山)
const SLOPE_LIMITS: [f32; 6] = [6.0, 5.5, 5.0, 5.0, 4.0, 4.0];

/// 亚类判定(与 scale::scale_bounds_for 同口径: <500m 丘陵按起伏 200 分低/高丘)
fn subclass_index(elev: f32, relief_m: f32) -> usize {
    if elev < 500.0 {
        if relief_m < 200.0 {
            0
        } else {
            1
        }
    } else if elev < 1000.0 {
        2
    } else if elev < 3500.0 {
        3
    } else if elev < 5000.0 {
        4
    } else {
        5
    }
}

/// 组件内参考坡面宽度 L 的中位数(米)
fn median_l_for(comp: &[usize], geometry: &SlopeGeometry) -> f32 {
    let mut ls: Vec<f32> = comp
        .iter()
        .map(|&i| geometry.local_width_m[i])
        .filter(|v| v.is_finite())
        .collect();
    ls.sort_by(|a, b| a.partial_cmp(b).unwrap());
    if ls.is_empty() {
        500.0
    } else {
        ls[ls.len() / 2]
    }
}

/// 在组件范围内填充掩膜内部小洞(接触组件外部的保持不填)
fn fill_small_holes(mask: &mut [bool], w: usize, h: usize, comp: &[usize], hole_max_cells: usize) {
    let n = w * h;
    let mut lab = vec![0u32; n];
    let mut cur = 0u32;
    let mut sizes: Vec<usize> = Vec::new();
    let mut touches_out: Vec<bool> = Vec::new();
    let mut stack: Vec<usize> = Vec::new();
    for &s0 in comp {
        if mask[s0] || lab[s0] != 0 {
            continue;
        }
        cur += 1;
        lab[s0] = cur;
        stack.push(s0);
        let mut sz = 0usize;
        let mut touches = false;
        while let Some(i) = stack.pop() {
            sz += 1;
            let x = (i % w) as i64;
            let y = (i / w) as i64;
            for (dx, dy) in [(-1i64, 0i64), (1, 0), (0, -1), (0, 1)] {
                let nx = x + dx;
                let ny = y + dy;
                if nx < 0 || ny < 0 || nx >= w as i64 || ny >= h as i64 {
                    touches = true;
                    continue;
                }
                let j = (ny as usize) * w + nx as usize;
                if !mask[j] && lab[j] == 0 {
                    lab[j] = cur;
                    stack.push(j);
                }
            }
        }
        sizes.push(sz);
        touches_out.push(touches);
    }
    for i in 0..n {
        let l = lab[i];
        if l > 0 && !touches_out[(l - 1) as usize] && sizes[(l - 1) as usize] <= hole_max_cells {
            mask[i] = true;
        }
    }
}

/// 自适应微起伏: 半径随局部坡面宽度 L 选择预计算层
#[derive(Debug, Clone)]
pub struct AdaptiveMicroRelief {
    pub relief_m: Vec<f32>,
    pub radius_m: Vec<f32>,
}

/// r_micro = clip(0.05*L, 25, 100) m; 逐像元取 [25,50,75,100] 最近层。
/// 层顺序计算, 不驻留全部层; 禁止用首个候选像元的半径生成全区唯一层。
pub fn adaptive_micro_relief(
    dem: &[f32],
    valid: &[bool],
    local_width_m: &[f32],
    shape: RasterShape,
) -> Result<AdaptiveMicroRelief> {
    let w = shape.width;
    let h = shape.height;
    let n = w * h;
    if dem.len() != n || valid.len() != n || local_width_m.len() != n {
        return Err(CoreError::Invalid("adaptive_micro_relief 输入长度不一致".into()));
    }
    const RADII: [f64; 4] = [25.0, 50.0, 75.0, 100.0];
    let mut relief_m = vec![f32::NAN; n];
    let mut radius_m = vec![0f32; n];
    for &radius in RADII.iter() {
        let r_px = ((radius / shape.resolution_m).round() as usize).max(1);
        let layer = crate::filter::focal_relief(dem, w, h, 2 * r_px + 1);
        for i in 0..n {
            if !valid[i] || !local_width_m[i].is_finite() {
                continue;
            }
            let target = (0.05 * local_width_m[i] as f64).clamp(25.0, 100.0);
            let nearest = RADII
                .iter()
                .copied()
                .min_by(|a, b| {
                    (a - target).abs().partial_cmp(&(b - target).abs()).unwrap()
                })
                .unwrap_or(25.0);
            if (nearest - radius).abs() < 1e-9 {
                relief_m[i] = layer[i];
                radius_m[i] = radius as f32;
            }
        }
    }
    Ok(AdaptiveMicroRelief { relief_m, radius_m })
}

/// 受山脊约束的候选闭运算桥接(同 reach 内、不穿脊), 再 8 连通标记。
/// 返回 (对象标签, 对象数)。
fn connected_objects_constrained(
    candidate: &[bool],
    ridge: &[bool],
    reach: &[u32],
    valid: &[bool],
    shape: RasterShape,
    bridge_radius_m: f64,
) -> (Vec<u32>, u32) {
    let w = shape.width;
    let h = shape.height;
    let n = w * h;
    // 桥接: 距候选 <= 半径 且 !ridge 且同 reach 的像元并入
    let mut bridged = candidate.to_vec();
    if bridge_radius_m > 0.0 {
        let r_px = (bridge_radius_m / shape.resolution_m).ceil() as usize;
        for y in 0..h {
            for x in 0..w {
                let i = y * w + x;
                if !valid[i] || bridged[i] || ridge[i] {
                    continue;
                }
                let mut hit = false;
                'outer: for dy in -(r_px as i64)..=(r_px as i64) {
                    for dx in -(r_px as i64)..=(r_px as i64) {
                        let nx = x as i64 + dx;
                        let ny = y as i64 + dy;
                        if nx < 0 || ny < 0 || nx >= w as i64 || ny >= h as i64 {
                            continue;
                        }
                        let j = (ny as usize) * w + nx as usize;
                        if candidate[j]
                            && valid[j]
                            && !ridge[j]
                            && (reach[i] == 0 || reach[j] == 0 || reach[i] == reach[j])
                        {
                            hit = true;
                            break 'outer;
                        }
                    }
                }
                if hit {
                    bridged[i] = true;
                }
            }
        }
    }
    // 8 连通标记(桥接像元也参与, 但最终对象掩膜仍以候选为准)
    let (lab, ncomp) = {
        let mut lab = vec![0u32; n];
        let mut cur = 0u32;
        let mut stack: Vec<usize> = Vec::new();
        for s0 in 0..n {
            if !bridged[s0] || lab[s0] != 0 {
                continue;
            }
            cur += 1;
            lab[s0] = cur;
            stack.push(s0);
            while let Some(i) = stack.pop() {
                let x = (i % w) as i64;
                let y = (i / w) as i64;
                for dy in -1i64..=1 {
                    for dx in -1i64..=1 {
                        let nx = x + dx;
                        let ny = y + dy;
                        if nx < 0 || ny < 0 || nx >= w as i64 || ny >= h as i64 {
                            continue;
                        }
                        let j = (ny as usize) * w + nx as usize;
                        if bridged[j] && lab[j] == 0 {
                            lab[j] = cur;
                            stack.push(j);
                        }
                    }
                }
            }
        }
        (lab, cur)
    };
    (lab, ncomp)
}

/// 检测盆地对象并重建完整边界
#[allow(clippy::too_many_arguments)]
pub fn detect_basins(
    dem: &[f32],
    valid: &[bool],
    shape: RasterShape,
    hydro: &HydroModel,
    units: &SlopeUnits,
    geometry: &SlopeGeometry,
    pyramid: &ScalePyramid,
    q_fused_coarse: &[f32],
    native_slope_p90_coarse: &[f32],
    cfg: &BasinConfig,
) -> Result<BasinResult> {
    let w = shape.width;
    let h = shape.height;
    let n = w * h;
    let res = shape.resolution_m;
    let cell_area = res * res;
    let tendency_factor = match cfg.tendency {
        BasinTendency::Strict => 0.85f32,
        BasinTendency::Standard => 1.00,
        BasinTendency::Loose => 1.15,
    };

    // 闭合洼地汇流区(规格 8.3)
    let mut closed_region = vec![false; n];
    {
        let mut stack: Vec<usize> = (0..n).filter(|&i| hydro.deep_sink[i]).collect();
        while let Some(i) = stack.pop() {
            let x = (i % w) as i64;
            let y = (i / w) as i64;
            for (dx, dy) in [
                (-1i64, 0i64),
                (1, 0),
                (0, -1),
                (0, 1),
                (-1, -1),
                (1, -1),
                (-1, 1),
                (1, 1),
            ] {
                let nx = x + dx;
                let ny = y + dy;
                if nx < 0 || ny < 0 || nx >= w as i64 || ny >= h as i64 {
                    continue;
                }
                let j = (ny as usize) * w + nx as usize;
                if !closed_region[j] && hydro.flow_to[j] == i as u32 {
                    closed_region[j] = true;
                    stack.push(j);
                }
            }
        }
    }

    // 自适应微起伏(米制层, 逐像元选层); L 因图幅截断缺失时以
    // 2*R0 兜底(坡面宽度的一阶估计), 保证微起伏场覆盖全部有效像元
    let width_for_micro: Vec<f32> = (0..n)
        .map(|i| {
            if geometry.local_width_m[i].is_finite() {
                geometry.local_width_m[i]
            } else {
                2.0 * pyramid.characteristic_scale_m[i]
            }
        })
        .collect();
    let amr = adaptive_micro_relief(dem, valid, &width_for_micro, shape)?;

    // >=2000m 层 DEV/H(闭合分支负地形判据)
    let (dev_2000, h_2000) = {
        let layer = pyramid
            .layers
            .iter()
            .find(|l| l.radius_m >= 2000.0)
            .unwrap_or(pyramid.layers.last().unwrap());
        (layer.deviation_m.clone(), layer.relief_m.clone())
    };

    // 多尺度低平保持的局部半径族(循环外一次; 逐像元内调用全图
    // 滤波是 O(n^2*r) 灾难, 真 DEM 上不可完成)
    let persist_layers: Vec<Vec<f32>> = [25.0f64, 50.0, 100.0, 200.0]
        .iter()
        .map(|&radius| {
            let r_px = ((radius / res).round() as usize).max(1);
            crate::filter::focal_relief(dem, w, h, 2 * r_px + 1)
        })
        .collect();

    // ---------- 双分支候选 ----------
    let mut closed_candidate = vec![false; n];
    let mut open_candidate = vec![false; n];
    for i in 0..n {
        if !valid[i] {
            continue;
        }
        let q = q_fused_coarse[i];
        if !q.is_finite() || q >= 0.45 {
            continue;
        }
        let h_star = pyramid.characteristic_relief_m[i].max(0.0);
        let subclass = SLOPE_LIMITS[subclass_index(dem[i], h_star)] * tendency_factor;
        let slope_i = native_slope_p90_coarse
            .get(i)
            .copied()
            .unwrap_or(f32::INFINITY);
        if slope_i > subclass {
            continue;
        }
        // 多尺度低平保持: 局部半径族查表(设计 7.1 微起伏层同源)
        {
            let th = (0.03 * h_star).clamp(3.0, 12.0).max(4.0) * tendency_factor;
            let mut persist = 0usize;
            let mut best_p = 0usize;
            for layer in &persist_layers {
                if layer[i].is_finite() && layer[i] <= th {
                    persist += 1;
                    best_p = best_p.max(persist);
                } else {
                    persist = 0;
                }
            }
            if best_p < 3 {
                continue;
            }
        }
        // ---- 闭合分支: 深洼汇流区或多尺度显著负地形 + DEV_2000 ----
        let neg_multi =
            dev_2000[i].is_finite() && dev_2000[i] <= -10.0f32.max(0.08 * h_2000[i]);
        if (closed_region[i] || neg_multi)
            && amr.relief_m[i].is_finite()
            && amr.relief_m[i] <= (0.03 * h_star).clamp(3.0, 12.0) * tendency_factor
        {
            closed_candidate[i] = true;
        }
        // ---- 开放分支: 河网邻近带 + HAND 上限 ----
        let dv = geometry.distance_to_valley_m[i];
        let l = geometry.local_width_m[i];
        let dv_max = if l.is_finite() {
            (0.15 * l).clamp(100.0, 500.0)
        } else {
            300.0
        };
        let hand_max = (0.015 * h_star + 2.0).clamp(3.0, 10.0) * tendency_factor;
        if dv.is_finite()
            && dv <= dv_max
            && geometry.hand_m[i].is_finite()
            && geometry.hand_m[i] <= hand_max
            && amr.relief_m[i].is_finite()
            && amr.relief_m[i] <= (0.025 * h_star + 3.0).clamp(4.0, 12.0) * tendency_factor
        {
            open_candidate[i] = true;
        }
    }

    // ---------- 对象形成(分支独立连通) ----------
    let mut objects: Vec<BasinObject> = Vec::new();
    let mut components: Vec<Vec<usize>> = Vec::new();
    let mut branches: Vec<BasinBranch> = Vec::new();
    let outside: Vec<bool> = (0..n)
        .map(|i| valid[i] && !closed_candidate[i] && !open_candidate[i])
        .collect();
    let (_src, dist_edge) = edt_with_index(&outside, w, h);
    let reach = &hydro.reaches.contributing_reach_id;
    let mut widths: Vec<f32> = geometry
        .local_width_m
        .iter()
        .copied()
        .filter(|v| v.is_finite() && *v > 0.0)
        .collect();
    widths.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let med_l_global = if widths.is_empty() {
        500.0
    } else {
        widths[widths.len() / 2]
    };
    let bridge_m = (0.03 * med_l_global as f64).clamp(25.0, 100.0);
    let mut object_id = vec![0u32; n];
    let mut next_obj = 0u32;
    // 开放分支先分组(有河网锚的语义更具体); 闭合只收未被开放
    // 声明的剩余低地, 双分支不再互相覆盖 object_id
    for (branch, cand) in [
        (BasinBranch::OpenValley, &open_candidate),
        (BasinBranch::Closed, &closed_candidate),
    ] {
        let (lab, ncomp) =
            connected_objects_constrained(cand, &units.ridge_mask, reach, valid, shape, bridge_m);
        for cid in 1..=ncomp as usize {
            let comp: Vec<usize> = (0..n)
                .filter(|&i| lab[i] as usize == cid && cand[i])
                .collect();
            if comp.is_empty() {
                continue;
            }
            next_obj += 1;
            for &i in &comp {
                object_id[i] = next_obj;
            }
            components.push(comp);
            branches.push(branch);
        }
    }

    // ---------- 对象特征与验收 ----------
    // 最小面积下限对应的像元数(小对象快速拒绝, 跳过剖面采样——
    // 真实 DEM 候选碎片数以十万计, 逐个小对象采样不可承受)
    let fast_reject_cells = ((25_000.0f64 / cell_area) as usize).max(1);
    for (k, comp) in components.iter().enumerate() {
        let branch = branches[k];
        let area_m2 = comp.len() as f64 * cell_area;
        if (comp.len() as f64) * cell_area < 25_000.0 {
            objects.push(BasinObject {
                id: (k + 1) as u32,
                area_m2,
                max_width_m: 0.0,
                median_width_m: 0.0,
                inner_relief_m: 0.0,
                surround_rise_m: 0.0,
                stream_connected: false,
                closed_depression: false,
                branch,
                rejection_flags: REJECT_AREA,
                accepted: false,
            });
            continue;
        }
        let _ = fast_reject_cells;
        let mut widths_px: Vec<f32> = Vec::with_capacity(comp.len());
        let mut max_width = 0f32;
        for &i in comp {
            let w_i = 2.0 * dist_edge[i] * res as f32;
            widths_px.push(w_i);
            if w_i > max_width {
                max_width = w_i;
            }
        }
        widths_px.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let median_width = widths_px[widths_px.len() / 2];
        let med_l = median_l_for(comp, geometry);
        let mut hs: Vec<f32> = comp
            .iter()
            .map(|&i| pyramid.characteristic_relief_m[i])
            .filter(|v| v.is_finite())
            .collect();
        hs.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let med_h = if hs.is_empty() { 50.0 } else { hs[hs.len() / 2] };
        let w_min = (0.08 * med_l).clamp(100.0, 350.0);
        let a_min = cfg
            .min_area_m2
            .max((0.005 * med_l as f64 * med_l as f64).clamp(25_000.0, 200_000.0));
        let h_inner_max = (0.08 * med_h).clamp(10.0, 30.0);
        // 内部起伏(宽度核心区)
        let inner_relief = {
            let mut zs: Vec<f32> = comp
                .iter()
                .filter(|&&i| dist_edge[i] * 2.0 * res as f32 >= w_min)
                .map(|&i| dem[i])
                .collect();
            if zs.is_empty() {
                0.0
            } else {
                zs.sort_by(|a, b| a.partial_cmp(b).unwrap());
                zs[(zs.len() as f32 * 0.95) as usize % zs.len()]
                    - zs[(zs.len() as f32 * 0.05) as usize % zs.len()]
            }
        };
        let inner_med = {
            let mut zs: Vec<f32> = comp.iter().map(|&i| dem[i]).collect();
            zs.sort_by(|a, b| a.partial_cmp(b).unwrap());
            zs[zs.len() / 2]
        };
        let required_surround = 10.0f32.max(0.05 * med_h);
        // 水文连通(HAND 链 + 河网邻接)
        let stream_connected = comp.iter().any(|&i| {
            hydro.stream_level[i] > 0
                || geometry.hand_m[i].is_finite()
                || {
                    let x = (i % w) as i64;
                    let y = (i / w) as i64;
                    ([(-1i64, 0i64), (1, 0), (0, -1), (0, 1), (-1, -1), (1, -1), (-1, 1), (1, 1)])
                        .iter()
                        .any(|&(dx, dy)| {
                            let nx = x + dx;
                            let ny = y + dy;
                            nx >= 0
                                && ny >= 0
                                && nx < w as i64
                                && ny < h as i64
                                && hydro.stream_level[(ny as usize) * w + nx as usize] > 0
                        })
                }
        });
        let closed_depression = comp.iter().any(|&i| closed_region[i]);
        // ---- 分支围限/出口判据 ----
        let mut rejection_flags = 0u16;
        #[allow(unused_assignments)]
        let mut surround_rise = 0.0f32;
        match branch {
            BasinBranch::Closed => {
                let cx_f =
                    comp.iter().map(|&i| (i % w) as f64).sum::<f64>() / comp.len() as f64;
                let cy_f =
                    comp.iter().map(|&i| (i / w) as f64).sum::<f64>() / comp.len() as f64;
                let r_eq_m = area_m2.sqrt().max(res);
                let r_start_px = (r_eq_m / res).ceil() as i64;
                let ring = (0.15 * med_l).clamp(150.0, 500.0);
                let r_end_px = ((r_eq_m + 2.0 * ring as f64) / res).ceil() as i64;
                let mut hit = 0usize;
                let mut total_dirs = 0usize;
                for d in 0..16 {
                    let ang = d as f64 * std::f64::consts::FRAC_PI_8;
                    let (dx, dy) = (ang.cos(), ang.sin());
                    let mut max_z = f32::NEG_INFINITY;
                    for st in r_start_px..=r_end_px {
                        let z = sample_z_at(dem, w, h, cx_f + dx * st as f64, cy_f + dy * st as f64);
                        if z.is_finite() && z > max_z {
                            max_z = z;
                        }
                    }
                    if max_z.is_finite() {
                        total_dirs += 1;
                        if max_z - inner_med >= required_surround {
                            hit += 1;
                        }
                    }
                }
                surround_rise = required_surround;
                let enclosed = total_dirs > 0 && hit * 10 >= total_dirs * 6;
                // 消歧: 有排水河网锚(hand 有限比例过半)且无深洼证据的
                // 低地是开放谷而非闭合盆——填充表面上 flow 恒通, 出口
                // 不可判据; 用排水证据区分(设计 7.2/7.3 分支语义)
                let hand_finite = comp
                    .iter()
                    .filter(|&&i| geometry.hand_m[i].is_finite())
                    .count();
                let open_evidence =
                    !closed_depression && hand_finite * 2 > comp.len();
                if !((enclosed || closed_depression) && !open_evidence) {
                    rejection_flags |= REJECT_ENCLOSURE;
                }
            }
            BasinBranch::OpenValley => {
                // 横向双侧抬升 + 纵向出口; 在对象前/中/后三个代表点
                // 采样, 且每组点同时尝试 flow 垂直对与平行对(flow 方向
                // 在纵横坡平局时退化, 谷横剖面抬升物理上>=纵剖面)
                // 剖面长度: 设计 clip(0.15L,150,500), 且不少于对象
                // 自身宽度(L 因图幅截断缺失时兜底, 上限仍守 500m)
                let prof_m = ((0.15 * med_l).clamp(150.0, 500.0) as f64)
                    .max((max_width as f64).clamp(150.0, 500.0));
                let prof_len = prof_m / res;
                let mut best_pair = [0.0f32; 2];
                for &center in [
                    comp[comp.len() / 4],
                    comp[comp.len() / 2],
                    comp[comp.len() * 3 / 4],
                ]
                .iter()
                {
                    let fx = (center % w) as i64;
                    let fy = (center / w) as i64;
                    let t = hydro.flow_to[center] as usize;
                    let (fdx, fdy) = if t < n && t != center {
                        let (tx, ty) = ((t % w) as i64 - fx, (t / w) as i64 - fy);
                        let m = (tx * tx + ty * ty).max(1) as f64;
                        (tx as f64 / m.sqrt(), ty as f64 / m.sqrt())
                    } else {
                        (0.0, 1.0)
                    };
                    for (px, py) in [(-fdy, fdx), (fdx, fdy), (1.0, 0.0), (0.0, 1.0)] {
                        let mut rise = [0.0f32; 2];
                        for (side, r_out) in rise.iter_mut().enumerate() {
                            let sgn = if side == 0 { 1.0 } else { -1.0 };
                            let mut max_z = f32::NEG_INFINITY;
                            let mut rr = 2.0f64;
                            while rr <= prof_len {
                                let z = sample_z_at(
                                    dem,
                                    w,
                                    h,
                                    fx as f64 + sgn * px * rr,
                                    fy as f64 + sgn * py * rr,
                                );
                                if z.is_finite() && z > max_z {
                                    max_z = z;
                                }
                                rr += 1.0;
                            }
                            *r_out = max_z - dem[center];
                        }
                        if rise[0].min(rise[1]) > best_pair[0].min(best_pair[1]) {
                            best_pair = rise;
                        }
                    }
                }
                surround_rise = best_pair[0].min(best_pair[1]);
                if !(best_pair[0] >= required_surround && best_pair[1] >= required_surround) {
                    rejection_flags |= REJECT_ENCLOSURE;
                }
                let center = comp[comp.len() / 2];
                let mut outlet = false;
                let mut cur = center;
                let mut steps = 0usize;
                loop {
                    let t2 = hydro.flow_to[cur] as usize;
                    if t2 >= n || t2 == cur {
                        outlet = true;
                        break;
                    }
                    if object_id[t2] == 0 && dem[t2] < dem[cur] {
                        outlet = true;
                        break;
                    }
                    cur = t2;
                    steps += 1;
                    if steps > w + h {
                        break;
                    }
                }
                if !outlet {
                    rejection_flags |= REJECT_HYDROLOGY;
                }
                if !stream_connected {
                    rejection_flags |= REJECT_HYDROLOGY;
                }
            }
        }
        if area_m2 < a_min {
            rejection_flags |= REJECT_AREA;
        }
        if !(max_width >= w_min && median_width >= 0.5 * w_min) {
            rejection_flags |= REJECT_WIDTH;
        }
        if inner_relief > h_inner_max {
            rejection_flags |= REJECT_INNER_RELIEF;
        }
        let accepted = rejection_flags == 0;
        objects.push(BasinObject {
            id: (k + 1) as u32,
            area_m2,
            max_width_m: max_width,
            median_width_m: median_width,
            inner_relief_m: inner_relief,
            surround_rise_m: surround_rise,
            stream_connected,
            closed_depression,
            branch,
            rejection_flags,
            accepted,
        });
    }

    // object_id 归一: 重叠域以被接受对象优先(开放分组先写, 闭合
    // 声明后写覆盖; 拒绝对象不占有重叠域)
    let accepted_remap: std::collections::HashMap<u32, u32> = objects
        .iter()
        .filter(|o| o.accepted)
        .map(|o| (o.id, o.id))
        .collect();
    for (k, obj) in objects.iter().enumerate() {
        if !obj.accepted {
            continue;
        }
        for &i in &components[k] {
            object_id[i] = *accepted_remap.get(&obj.id).unwrap_or(&obj.id);
        }
    }

    // ---------- 核心与受约束重建 ----------
    let mut core = vec![false; n];
    let mut mask = vec![false; n];
    for (k, obj) in objects.iter().enumerate() {
        if !obj.accepted {
            continue;
        }
        let comp = &components[k];
        let med_l = median_l_for(comp, geometry);
        let w_min = (0.08 * med_l).clamp(100.0, 350.0);
        let mut obj_core = Vec::new();
        for &i in comp {
            if dist_edge[i] * 2.0 * res as f32 >= w_min {
                core[i] = true;
                obj_core.push(i);
                mask[i] = true;
            }
        }
        if obj_core.is_empty() {
            continue;
        }
        let obj_lab_val = object_id[comp[0]];
        let mut stack = obj_core;
        while let Some(i) = stack.pop() {
            let x = (i % w) as i64;
            let y = (i / w) as i64;
            for (dx, dy) in [
                (-1i64, 0i64),
                (1, 0),
                (0, -1),
                (0, 1),
                (-1, -1),
                (1, -1),
                (-1, 1),
                (1, 1),
            ] {
                let nx = x + dx;
                let ny = y + dy;
                if nx < 0 || ny < 0 || nx >= w as i64 || ny >= h as i64 {
                    continue;
                }
                let j = (ny as usize) * w + nx as usize;
                if object_id[j] == obj_lab_val && !mask[j] {
                    mask[j] = true;
                    stack.push(j);
                }
            }
        }
        let hole_max_cells = ((0.1 * obj.area_m2).min(20_000.0) / cell_area).ceil() as usize;
        fill_small_holes(&mut mask, w, h, comp, hole_max_cells);
    }

    Ok(BasinResult {
        candidate: closed_candidate
            .iter()
            .zip(open_candidate.iter())
            .map(|(&a, &b)| a || b)
            .collect(),
        core,
        mask,
        objects,
        object_id,
        closed_candidate,
        open_valley_candidate: open_candidate,
    })
}

/// 双线性采样(对象剖面用)
fn sample_z_at(dem: &[f32], w: usize, h: usize, fx: f64, fy: f64) -> f32 {
    let x0 = fx.floor() as isize;
    let y0 = fy.floor() as isize;
    let g = |xx: isize, yy: isize| -> f32 {
        if xx < 0 || yy < 0 || xx >= w as isize || yy >= h as isize {
            f32::NAN
        } else {
            dem[(yy as usize) * w + xx as usize]
        }
    };
    let z00 = g(x0, y0);
    let z10 = g(x0 + 1, y0);
    let z01 = g(x0, y0 + 1);
    let z11 = g(x0 + 1, y0 + 1);
    let gx = fx - x0 as f64;
    let gy = fy - y0 as f64;
    let v = z00 as f64 * (1.0 - gx) * (1.0 - gy)
        + z10 as f64 * gx * (1.0 - gy)
        + z01 as f64 * (1.0 - gx) * gy
        + z11 as f64 * gx * gy;
    if v.is_finite() { v as f32 } else { f32::NAN }
}

/// 原生盆地边界重建: 上采样接受核心, 在原生候选网格内 geodesic 重建
#[allow(clippy::too_many_arguments)]
pub fn reconstruct_basin_native(
    coarse: &BasinResult,
    coarse_shape: RasterShape,
    q_fused: &[f32],
    fine: &crate::fine_position::FinePositionEvidence,
    ridge_native: &[bool],
    valid: &[bool],
    native_shape: RasterShape,
) -> Result<Vec<bool>> {
    let nw = native_shape.width;
    let nh = native_shape.height;
    let n = nw * nh;
    let cw = coarse_shape.width;
    let mut native_mask = vec![false; n];
    let mut seeds: Vec<usize> = Vec::new();
    for cy in 0..coarse_shape.height {
        for cx in 0..cw {
            let ci = cy * cw + cx;
            if !coarse.core[ci] {
                continue;
            }
            let oid = coarse.object_id[ci];
            let accepted = coarse
                .objects
                .get((oid as usize).saturating_sub(1))
                .map(|o| o.accepted)
                .unwrap_or(false);
            if !accepted {
                continue;
            }
            let nx = (((cx as f64 + 0.5) * coarse_shape.resolution_m
                / native_shape.resolution_m)
                .floor() as usize)
                .min(nw - 1);
            let ny = (((cy as f64 + 0.5) * coarse_shape.resolution_m
                / native_shape.resolution_m)
                .floor() as usize)
                .min(nh - 1);
            let ni = ny * nw + nx;
            if valid[ni] {
                seeds.push(ni);
            }
        }
    }
    if seeds.is_empty() {
        return Ok(native_mask);
    }
    // 原生允许域 = 上采样的同对象候选域(粗层 object_id 最近邻映射),
    // 防止 geodesic 泛洪穿越坡下带把远处低平区连成本对象
    let obj_native: Vec<u32> = (0..n)
        .map(|i| {
            let sx = (((i % nw) as f64 * native_shape.resolution_m
                / coarse_shape.resolution_m) as usize)
                .min(cw - 1);
            let sy = (((i / nw) as f64 * native_shape.resolution_m
                / coarse_shape.resolution_m) as usize)
                .min(coarse_shape.height - 1);
            coarse.object_id[sy * cw + sx]
        })
        .collect();
    // 允许域 = 所有"被接受对象"的上采样候选域(多对象各自重建,
    // 互不连通的低地不会被串接)
    // 重建域为分支级: 接受对象所属分支的完整候选上采样域
    // (对象级域在双分支重叠时互相挤占, 会丢盆心; 分支级配合
    // q<0.45 + 无脊的 geodesic 约束已足够)
    let accepted_closed = coarse
        .objects
        .iter()
        .any(|o| o.accepted && o.branch == BasinBranch::Closed);
    let accepted_open = coarse
        .objects
        .iter()
        .any(|o| o.accepted && o.branch == BasinBranch::OpenValley);
    let branch_cand_native: Vec<bool> = (0..n)
        .map(|i| {
            let sx = (((i % nw) as f64 * native_shape.resolution_m
                / coarse_shape.resolution_m) as usize)
                .min(cw - 1);
            let sy = (((i / nw) as f64 * native_shape.resolution_m
                / coarse_shape.resolution_m) as usize)
                .min(coarse_shape.height - 1);
            let ci = sy * cw + sx;
            (accepted_closed && coarse.closed_candidate[ci])
                || (accepted_open && coarse.open_valley_candidate[ci])
        })
        .collect();
    let _ = obj_native;
    let eligible = |i: usize| -> bool {
        valid[i]
            && !ridge_native[i]
            && q_fused[i].is_finite()
            && q_fused[i] < 0.45
            && !(fine.normalized_tpi[i].is_finite() && fine.normalized_tpi[i] >= 0.50)
            && branch_cand_native[i]
    };
    let mut stack = Vec::new();
    for &s in &seeds {
        if eligible(s) {
            native_mask[s] = true;
            stack.push(s);
        }
    }
    while let Some(i) = stack.pop() {
        let x = (i % nw) as i64;
        let y = (i / nw) as i64;
        for (dx, dy) in [
            (-1i64, 0i64),
            (1, 0),
            (0, -1),
            (0, 1),
            (-1, -1),
            (1, -1),
            (-1, 1),
            (1, 1),
        ] {
            let nx = x + dx;
            let ny = y + dy;
            if nx < 0 || ny < 0 || nx >= nw as i64 || ny >= nh as i64 {
                continue;
            }
            let j = (ny as usize) * nw + nx as usize;
            if !native_mask[j] && eligible(j) {
                native_mask[j] = true;
                stack.push(j);
            }
        }
    }
    Ok(native_mask)
}
