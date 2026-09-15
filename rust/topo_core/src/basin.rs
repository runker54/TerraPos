//! 盆地对象识别: 低平候选 -> 宽度核心 -> 对象检验 -> 受约束边界重建。
//!
//! 候选判据全部使用米制阈值并在所属模块边界一次换算; 对象接受采用
//! 面积/宽度/内起伏/围限/水文连通/多尺度保持多重判据; 通过对象仅从
//! 宽度核心在原候选域内重建完整边界, 不输出纯腐蚀核心。

use crate::distance::edt_with_index;
use crate::error::{CoreError, Result};
use crate::geomorphon::MorphEvidence;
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
    morph: &MorphEvidence,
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

    // 闭合洼地汇流区(规格 8.3: 独立水文子系统): 从深洼环沿 flow_to
    // 反向 BFS; 洼地豁免只授予区内像元, 深洼环(溢口边缘)本身不豁免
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

    // 1) 像元候选: 下部证据 + 低 q + 低坡 + 微平(自适应半径) + 近水/洼地 + 多尺度保持
    let mut candidate = vec![false; n];
    let amr = adaptive_micro_relief(dem, valid, &geometry.local_width_m, shape)?;
    let relief_micro = amr.relief_m;
    for i in 0..n {
        if !valid[i] || !morph.lower[i].is_finite() {
            continue;
        }
        if morph.lower[i] <= morph.upper[i] {
            continue;
        }
        let q = geometry.q_hydro[i];
        if !q.is_finite() || q >= 0.45 {
            continue;
        }
        let h_star = pyramid.characteristic_relief_m[i].max(0.0);
        let _l = geometry.local_width_m[i];
        let slope_limit = SLOPE_LIMITS[subclass_index(dem[i], h_star)] * tendency_factor;
        if morph.slope_deg[i] > slope_limit {
            continue;
        }
        let h_micro_max = (0.03 * h_star).clamp(3.0, 12.0) * tendency_factor;
        if !(relief_micro[i].is_finite() && relief_micro[i] <= h_micro_max) {
            continue;
        }
        let hand_max = (0.02 * h_star + 2.0).clamp(5.0, 20.0) * tendency_factor;
        let hand_i = geometry.hand_m[i];
        let in_stream_band = hand_i.is_finite() && hand_i <= hand_max;
        // 豁免仅授予无水文锚(链上无河网, HAND 为 NaN)的洼内像元
        // (喀斯特型洼底); 有锚的内坡像元仍按 HAND 判据执行
        let in_closed = closed_region[i] && !geometry.hand_m[i].is_finite();
        if !(in_stream_band || in_closed) {
            continue;
        }
        // 三连续尺度低平保持: 用逐尺度四分位距(对远处围限高地稳健)
        let mut persist = 0usize;
        let mut best = 0usize;
        for layer in &pyramid.layers {
            let iqr = layer.quartile_spread_m[i];
            if iqr.is_finite() && iqr <= h_micro_max.max(12.0) {
                persist += 1;
                best = best.max(persist);
            } else {
                persist = 0;
            }
        }
        if best < 3 && !(in_closed && best >= 1) {
            continue;
        }
        candidate[i] = true;
    }

    // 2) 对象组成: 受脊约束的 8 邻域连通组件(设计 7.4/本轮 Task 8)——
    // subcatchment/reach 只约束桥接, 不定义对象身份; 同 reach 下
    // 空间不连通的低地必须是两个对象
    let mut objects: Vec<BasinObject> = Vec::new();
    let mut components: Vec<Vec<usize>> = Vec::new();
    let outside: Vec<bool> = (0..n).map(|i| valid[i] && !candidate[i]).collect();
    let (_src, dist_edge) = edt_with_index(&outside, w, h);
    let reach = &hydro.reaches.contributing_reach_id;
    // 桥接半径: clip(0.03*中位 L, 25, 100) m
    let mut widths: Vec<f32> = geometry
        .local_width_m
        .iter()
        .copied()
        .filter(|v| v.is_finite() && *v > 0.0)
        .collect();
    widths.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let med_l_global = if widths.is_empty() { 500.0 } else { widths[widths.len() / 2] };
    let bridge_m = (0.03 * med_l_global as f64).clamp(25.0, 100.0);
    let (obj_lab, obj_count) =
        connected_objects_constrained(&candidate, &units.ridge_mask, reach, valid, shape, bridge_m);
    for cid in 1..=obj_count as usize {
        let comp: Vec<usize> = (0..n).filter(|&i| obj_lab[i] as usize == cid).collect();
        // 桥接像元不计入候选对象(仅用于连通), 过滤回纯候选
        let comp: Vec<usize> = comp.into_iter().filter(|&i| candidate[i]).collect();
        if comp.is_empty() {
            continue;
        }
        components.push(comp);
    }
    let lab = obj_lab.clone();
    for (k, comp) in components.iter().enumerate() {
        if comp.is_empty() {
            continue;
        }
        let area_m2 = comp.len() as f64 * cell_area;
        // 宽度分布: 组件内到边界的 EDT
        let mut widths: Vec<f32> = Vec::with_capacity(comp.len());
        let mut max_width = 0f32;
        for &i in comp {
            let w_i = 2.0 * dist_edge[i] * res as f32;
            widths.push(w_i);
            if w_i > max_width {
                max_width = w_i;
            }
        }
        widths.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let median_width = widths[widths.len() / 2];
        let med_l = median_l_for(comp, geometry);
        let inner_med = {
            let mut zs: Vec<f32> = comp.iter().map(|&i| dem[i]).collect();
            zs.sort_by(|a, b| a.partial_cmp(b).unwrap());
            zs[zs.len() / 2]
        };
        let mut hs: Vec<f32> = comp
            .iter()
            .map(|&i| pyramid.characteristic_relief_m[i])
            .filter(|v| v.is_finite())
            .collect();
        hs.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let med_h = if hs.is_empty() { 50.0 } else { hs[hs.len() / 2] };
        let required_surround = 10.0f32.max(0.05 * med_h);
        // 方向围限剖面: 16 方向从等效半径向外扫描 ring 半径,
        // 统计剖面最大高差达标的方向占比(环带统计会被候选域
        // 形状稀释, 方向剖面才表达"周围存在围限高地"的语义)
        let ring_radius = (0.15 * med_l).clamp(150.0, 500.0);
        let cx_f = comp.iter().map(|&i| (i % w) as f64).sum::<f64>() / comp.len() as f64;
        let cy_f = comp.iter().map(|&i| (i / w) as f64).sum::<f64>() / comp.len() as f64;
        let r_eq_m = area_m2.sqrt().max(res);
        let r_start_px = (r_eq_m / res).ceil() as i64;
        // 扫描距离取 2*ring: 保证围限高地在近邻搜索范围内
        let r_end_px = ((r_eq_m + 2.0 * ring_radius as f64) / res).ceil() as i64;
        let sample_z = |fx: f64, fy: f64| -> f32 {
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
        };
        let mut dir_rises: Vec<f32> = Vec::new();
        for d in 0..16 {
            let ang = d as f64 * std::f64::consts::FRAC_PI_8;
            let (dx, dy) = (ang.cos(), ang.sin());
            let mut max_z = f32::NEG_INFINITY;
            for s in r_start_px..=r_end_px {
                let z = sample_z(
                    cx_f + dx * s as f64,
                    cy_f + dy * s as f64,
                );
                if z.is_finite() && z > max_z {
                    max_z = z;
                }
            }
            if max_z.is_finite() {
                dir_rises.push(max_z - inner_med);
            }
        }
        dir_rises.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let hit_ratio = if dir_rises.is_empty() {
            0.0
        } else {
            dir_rises
                .iter()
                .filter(|&&r| r >= required_surround)
                .count() as f64
                / dir_rises.len() as f64
        };
        let surround_rise = dir_rises.last().copied().unwrap_or(0.0);
        let surround_ok = hit_ratio >= 0.6;
        // 水文连通(规格 8.3/11.4): 对象含河网像元, 或任一像元的 HAND
        // 有限(HAND 有限 <=> 其 D8 链上存在河网锚, 即水文连通); persist
        // 隔离带可能使河网不在候选域内, 邻接与 HAND 链两种路径都接受
        let stream_connected = comp.iter().any(|&i| {
            hydro.stream_level[i] > 0
                || geometry.hand_m[i].is_finite() || {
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
        let id = k as u32 + 1;
        // 对象判据(米制阈值一次生成)
        let w_min = (0.12 * med_l).clamp(150.0, 500.0);
        let a_min = cfg
            .min_area_m2
            .max((0.015 * med_l as f64 * med_l as f64).clamp(50_000.0, 500_000.0));
        let h_inner_max = (0.08 * med_h).clamp(10.0, 30.0);
        let has_core = max_width >= w_min && median_width >= 0.5 * w_min;
        // 内部起伏在宽度核心区计算(核心代表盆底平坦部分,
        // 全候选域会混入坡脚过渡带高值)
        let inner_relief = {
            let mut zs: Vec<f32> = comp
                .iter()
                .filter(|&&i| dist_edge[i] * 2.0 >= w_min)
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
        let accepted = area_m2 >= a_min
            && has_core
            && inner_relief <= h_inner_max
            && surround_ok
            && (stream_connected || closed_depression);
        objects.push(BasinObject {
            id,
            area_m2,
            max_width_m: max_width,
            median_width_m: median_width,
            inner_relief_m: inner_relief,
            surround_rise_m: surround_rise,
            stream_connected,
            closed_depression,
            accepted,
        });
    }

    // 3) 核心与受约束重建: 接受对象从宽度核心在原候选组件内 geodesic 扩展
    let mut core = vec![false; n];
    let mut mask = vec![false; n];
    for (k, obj) in objects.iter().enumerate() {
        if !obj.accepted {
            continue;
        }
        let comp = &components[k];
        let w_min = (0.12 * median_l_for(comp, geometry)).clamp(150.0, 500.0);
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
        let mut stack = obj_core.clone();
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
                if candidate[j] && lab[j] as usize == k && !mask[j] {
                    mask[j] = true;
                    stack.push(j);
                }
            }
        }
        let hole_max_cells = ((0.1 * obj.area_m2).min(20_000.0) / cell_area).ceil() as usize;
        fill_small_holes(&mut mask, w, h, comp, hole_max_cells);
    }

    Ok(BasinResult {
        candidate,
        core,
        mask,
        objects,
        object_id: obj_lab,
    })
}
