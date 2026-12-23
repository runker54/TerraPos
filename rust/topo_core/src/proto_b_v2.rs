//! 西南区 8 类地形部位自动获取引擎（Proto-B v2.1 · 两级物理解耦 + 盆地强判据 + 窄臂剪除 + 图斑核环精判）。
//!
//! 严格逐算子对齐 `cultivated-land-evaluation/src/preparation/terrain_position.py`：
//! - 编码域（精确 8 类，0=NoData 保留）：
//!   `1=山间盆地, 2=宽谷盆地, 3=丘陵下部, 4=丘陵中部, 5=丘陵上部, 6=山地坡下, 7=山地坡中, 8=山地坡上`
//! - Level-1A 宏观地貌：`z_macro < 500 m && rel_macro <= 500 m` 为丘陵（无盆地，低平归 `3`）；
//!   其余（含 `<500 m` 但 `1 km` 起伏 `>500 m` 深切峡谷）为山地。
//! - Level-2 连续相对坡位：三尺度谷脊包络（180 / 480 / 960 m）融合得 `h_rel ∈ [0, 1]`。
//! - Level-1B 山地对象级盆地：~30 m 分析层轻度平滑坡度（`σ=0.5 px`，`<=6.0°`）提取平坦底面，
//!   禁用闭运算与全量补洞（3×3 开运算切窄喉 + `<2.0 ha` 4-邻域小孔填补），叠加 `σ=300 m` 趋势面
//!   去趋势起伏（`<=20.0 m`）、OLS 平面倾角（`<=3.0°`）、自适应外环 `R_ring = clip(1.5*W_in, 600, 2500) m`
//!   16 方位 P90 围限抬升（`>=50.0 m`）与正向双翼宽谷判据（`W >= 300 m`），未达标自然回落山地斜坡；
//!   已接受对象按 `basin_min_width_m / 2` 执行 EDT 开运算剪除窄臂。
//! - Level-2B 零跨界正则化：`5×5` 域内众数平滑 + `<0.81 ha` 稀疏波前吸收 + `HC-05` 山顶缓台护栏。
//! - Level-3 图斑核环精判 API：核心×0.70 + ±90 m 语境环×0.30、`slp_core <= 6.0°` 坡度守卫、
//!   `HC-05` 护栏及基于隶属度 `F_i` 代价矩阵 `C_ij = |F_i - F_j|` 的最小期望风险判别。

use crate::error::{CoreError, Result};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::VecDeque;
use std::time::Instant;

// =============================================================================
// 精确 8 类枚举、西南区隶属度与标准调色板
// =============================================================================

pub const CLASS_NAMES: [(u8, &str); 8] = [
    (1, "山间盆地"),
    (2, "宽谷盆地"),
    (3, "丘陵下部"),
    (4, "丘陵中部"),
    (5, "丘陵上部"),
    (6, "山地坡下"),
    (7, "山地坡中"),
    (8, "山地坡上"),
];

/// 西南区（黔桂高原 / 渝鄂湘黔 / 川滇高原）精确隶属度 F_i（下标 1..=8）
pub const MEMBERSHIP_F: [f64; 9] = [0.0, 0.86, 0.95, 0.84, 0.77, 0.62, 0.75, 0.65, 0.47];

/// 标准 8 类 RGB 调色板（0=NoData 黑）
pub const COLORMAP_RGB: [[u8; 3]; 9] = [
    [0, 0, 0],
    [27, 158, 119],  // 1 山间盆地 #1B9E77
    [56, 168, 224],  // 2 宽谷盆地 #38A8E0
    [166, 217, 106], // 3 丘陵下部 #A6D96A
    [102, 189, 99],  // 4 丘陵中部 #66BD63
    [26, 152, 80],   // 5 丘陵上部 #1A9850
    [254, 224, 139], // 6 山地坡下 #FEE08B
    [244, 140, 66],  // 7 山地坡中 #F48C42
    [215, 48, 39],   // 8 山地坡上 #D73027
];

pub const HEX_COLORS: [&str; 9] = [
    "#000000",
    "#1B9E77",
    "#38A8E0",
    "#A6D96A",
    "#66BD63",
    "#1A9850",
    "#FEE08B",
    "#F48C42",
    "#D73027",
];

const SMALL_PATCH_HA: f64 = 0.81;
const MIN_IB_VALID_SECTORS: usize = 10;
const REVIEW_CONF_THRESHOLD: f64 = 0.45;

pub fn class_name(code: u8) -> &'static str {
    CLASS_NAMES
        .iter()
        .find(|(c, _)| *c == code)
        .map(|(_, n)| *n)
        .unwrap_or("NoData")
}

pub fn classification_cmap() -> [[u8; 3]; 256] {
    let mut cmap = [[0u8; 3]; 256];
    for (i, col) in COLORMAP_RGB.iter().enumerate() {
        cmap[i] = *col;
    }
    cmap
}

// =============================================================================
// 参数与结果结构体
// =============================================================================

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProtoBParams {
    /// 西南区官方丘山海拔分界（m，默认 500.0）
    pub hill_elev_max_m: f64,
    /// <500 m 但 1 km 起伏 > 此阈值的深切峡谷归山地（m，默认 500.0）
    pub hill_relief_max_m: f64,
    /// 盆地最小面积（ha，默认 33.3 ≈ 500 亩贵州坝区口径）
    pub basin_min_ha: f64,
    /// 盆地最小内切全宽（m，默认 150.0）
    pub basin_min_width_m: f64,
    /// 图斑级核心坡度守卫上限（°，默认 6.0）
    pub basin_slope_guard_deg: f64,
    /// 盆底平坦坡度上限（°，默认 6.0）
    pub basin_floor_slope_deg: f64,
    /// 单方位外环 P90 围限抬升门槛（m，默认 50.0）
    pub basin_rim_rise_m: f64,
    /// 去趋势后盆底内部起伏上限（m，默认 20.0）
    pub basin_max_inner_relief_m: f64,
    /// 宽谷盆地最小谷底全宽（m，默认 300.0）
    pub wide_valley_min_width_m: f64,
}

impl Default for ProtoBParams {
    fn default() -> Self {
        Self {
            hill_elev_max_m: 500.0,
            hill_relief_max_m: 500.0,
            basin_min_ha: 33.3,
            basin_min_width_m: 150.0,
            basin_slope_guard_deg: 6.0,
            basin_floor_slope_deg: 6.0,
            basin_rim_rise_m: 50.0,
            basin_max_inner_relief_m: 20.0,
            wide_valley_min_width_m: 300.0,
        }
    }
}

impl ProtoBParams {
    pub fn validate(&self) -> Result<()> {
        if !self.hill_elev_max_m.is_finite() || self.hill_elev_max_m < 0.0 {
            return Err(CoreError::Invalid("hill_elev_max_m 必须为非负有限数".into()));
        }
        if !self.hill_relief_max_m.is_finite() || self.hill_relief_max_m < 0.0 {
            return Err(CoreError::Invalid("hill_relief_max_m 必须为非负有限数".into()));
        }
        if !self.basin_min_ha.is_finite() || self.basin_min_ha <= 0.0 {
            return Err(CoreError::Invalid("basin_min_ha 必须为正有限数".into()));
        }
        if !self.basin_min_width_m.is_finite() || self.basin_min_width_m <= 0.0 {
            return Err(CoreError::Invalid("basin_min_width_m 必须为正有限数".into()));
        }
        if !self.basin_slope_guard_deg.is_finite()
            || self.basin_slope_guard_deg <= 0.0
            || self.basin_slope_guard_deg > 45.0
        {
            return Err(CoreError::Invalid(
                "basin_slope_guard_deg 必须在 (0, 45] 范围内".into(),
            ));
        }
        if !self.basin_floor_slope_deg.is_finite()
            || self.basin_floor_slope_deg <= 0.0
            || self.basin_floor_slope_deg > 30.0
        {
            return Err(CoreError::Invalid(
                "basin_floor_slope_deg 必须在 (0, 30] 范围内".into(),
            ));
        }
        if !self.basin_rim_rise_m.is_finite() || self.basin_rim_rise_m <= 0.0 {
            return Err(CoreError::Invalid("basin_rim_rise_m 必须为正有限数".into()));
        }
        if !self.basin_max_inner_relief_m.is_finite() || self.basin_max_inner_relief_m <= 0.0 {
            return Err(CoreError::Invalid(
                "basin_max_inner_relief_m 必须为正有限数".into(),
            ));
        }
        if !self.wide_valley_min_width_m.is_finite() || self.wide_valley_min_width_m <= 0.0 {
            return Err(CoreError::Invalid(
                "wide_valley_min_width_m 必须为正有限数".into(),
            ));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct BasinRejectedStats {
    pub small: usize,
    pub narrow: usize,
    pub low_rim: usize,
    pub inner_relief: usize,
    pub tilted: usize,
    pub not_enclosed: usize,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct BasinStats {
    pub total: usize,
    #[serde(rename = "IB")]
    pub ib: usize,
    #[serde(rename = "WV")]
    pub wv: usize,
    pub pruned_ha: f64,
    pub rejected: BasinRejectedStats,
    pub adaptive_r_ring_range_m: [f64; 2],
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mean_r_ring_m: Option<f64>,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct StageTimings {
    pub level1_macro_s: f64,
    pub level2_hrel_s: f64,
    pub level1_basin_s: f64,
    pub assemble_reg_s: f64,
    pub grid_total_s: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ClassReportRow {
    pub code: u8,
    pub name: String,
    pub membership_f: f64,
    pub color: String,
    pub pixels: usize,
    pub area_km2: f64,
    pub pct: f64,
    pub patches: usize,
    pub median_patch_ha: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ReportParams {
    pub topo_mode: String,
    pub hill_elev_max_m: f64,
    pub hill_relief_max_m: f64,
    pub basin_min_ha: f64,
    pub basin_min_width_m: f64,
    pub basin_slope_guard_deg: f64,
    pub basin_floor_slope_deg: f64,
    pub basin_rim_rise_m: f64,
    pub basin_max_inner_relief_m: f64,
    pub wide_valley_min_width_m: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProtoBRasterReport {
    pub algorithm: String,
    pub crs: String,
    pub width: usize,
    pub height: usize,
    pub cell_size_x_m: f64,
    pub cell_size_y_m: f64,
    pub total_valid_px: usize,
    pub total_valid_km2: f64,
    pub total_patches: usize,
    pub basin_objects: BasinStats,
    pub by_class: Vec<ClassReportRow>,
    pub timings_s: StageTimings,
    pub params: ReportParams,
}

pub struct ProtoBGridResult {
    pub class_grid: Vec<u8>,
    pub slope_smooth: Vec<f32>,
    pub h_rel: Vec<f32>,
    pub rel_macro: Vec<f32>,
    pub z_macro: Vec<f32>,
    pub tpi300: Vec<f32>,
    pub tpi1800: Vec<f32>,
    pub cls_w: Vec<u8>,
    pub work_width: usize,
    pub work_height: usize,
    pub work_res_m: f64,
    pub coarse_res_m: f64,
    pub work_factor: usize,
    pub fields_at_work_res: bool,
    pub all_src_valid: bool,
    pub basin_stats: BasinStats,
    pub timings: StageTimings,
}

// =============================================================================
// 基础数值与边界算子（精确对齐 NumPy / SciPy 语义）
// =============================================================================

#[derive(Clone, Copy)]
struct SendPtr<P>(P);
unsafe impl<P> Send for SendPtr<P> {}
unsafe impl<P> Sync for SendPtr<P> {}
impl<P> std::ops::Deref for SendPtr<P> {
    type Target = P;
    fn deref(&self) -> &P {
        &self.0
    }
}

#[inline]
fn round_even_usize(v: f64) -> usize {
    v.round_ties_even().max(0.0) as usize
}

#[inline]
fn reflect_index(mut idx: isize, len: usize) -> usize {
    // SciPy mode='reflect': d c b a | a b c d | d c b a
    if len <= 1 {
        return 0;
    }
    let period = (2 * len) as isize;
    idx = idx.rem_euclid(period);
    if idx >= len as isize {
        (period - 1 - idx) as usize
    } else {
        idx as usize
    }
}

#[inline]
fn nearest_index(idx: isize, len: usize) -> usize {
    if len <= 1 {
        0
    } else {
        idx.clamp(0, len as isize - 1) as usize
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum BoundaryMode {
    Nearest,
    Reflect,
}

#[inline]
fn map_idx(idx: isize, len: usize, mode: BoundaryMode) -> usize {
    match mode {
        BoundaryMode::Nearest => nearest_index(idx, len),
        BoundaryMode::Reflect => reflect_index(idx, len),
    }
}

/// 分离式 2D 高斯滤波（精确对齐 `scipy.ndimage.gaussian_filter(..., mode='reflect', truncate=4.0)`）。
pub(crate) fn gaussian_filter_reflect(src: &[f32], w: usize, h: usize, sigma: f64) -> Vec<f32> {
    if sigma <= 1e-6 || w == 0 || h == 0 {
        return src.to_vec();
    }
    let lw = (4.0 * sigma + 0.5).floor() as isize;
    let klen = (2 * lw + 1) as usize;
    let mut kernel = vec![0f64; klen];
    let inv_2s2 = 1.0 / (2.0 * sigma * sigma);
    let mut sum = 0f64;
    for i in -lw..=lw {
        let v = (-(i * i) as f64 * inv_2s2).exp();
        kernel[(i + lw) as usize] = v;
        sum += v;
    }
    for v in &mut kernel {
        *v /= sum;
    }

    let mut tmp = vec![0f32; w * h];
    let src_p = SendPtr(src.as_ptr());
    tmp.par_chunks_mut(w).enumerate().for_each(|(y, row)| {
        let sp = *src_p;
        let base = y * w;
        for (x, out) in row.iter_mut().enumerate() {
            let xi = x as isize;
            let mut acc = 0f64;
            if xi >= lw && xi + lw < w as isize {
                let start = base + (xi - lw) as usize;
                for (ki, &kv) in kernel.iter().enumerate() {
                    acc += unsafe { *sp.add(start + ki) } as f64 * kv;
                }
            } else {
                for (ki, &kv) in kernel.iter().enumerate() {
                    let sx = reflect_index(xi + ki as isize - lw, w);
                    acc += unsafe { *sp.add(base + sx) } as f64 * kv;
                }
            }
            *out = acc as f32;
        }
    });

    let mut dst = vec![0f32; w * h];
    let tmp_p = SendPtr(tmp.as_ptr());
    dst.par_chunks_mut(w).enumerate().for_each(|(y, row)| {
        let tp = *tmp_p;
        let yi = y as isize;
        let mut sy_idx = vec![0usize; klen];
        for (ki, slot) in sy_idx.iter_mut().enumerate() {
            *slot = reflect_index(yi + ki as isize - lw, h) * w;
        }
        for (x, out) in row.iter_mut().enumerate() {
            let mut acc = 0f64;
            for (ki, &kv) in kernel.iter().enumerate() {
                acc += unsafe { *tp.add(sy_idx[ki] + x) } as f64 * kv;
            }
            *out = acc as f32;
        }
    });
    dst
}

/// 一维滑动极值（单调队列 O(N)，精确对齐 scipy `minimum_filter`/`maximum_filter` 的 `origin` 奇偶窗定义）。
/// 对输出位置 `i`，窗口覆盖输入 `[i - half_lo, i + half_hi]`，其中
/// `half_lo = size/2 + origin`, `half_hi = size - 1 - half_lo`。
fn minmax_1d_line(
    line: &[f32],
    out: &mut [f32],
    size: usize,
    want_max: bool,
    mode: BoundaryMode,
    origin: isize,
    deque: &mut VecDeque<(isize, f32)>,
) {
    let n = line.len();
    if n == 0 {
        return;
    }
    let half_lo = (size / 2) as isize + origin;
    let half_hi = (size as isize - 1) - half_lo;
    let start_in = -half_lo;
    let end_in = (n as isize - 1) + half_hi;
    let win = size as isize;

    deque.clear();
    let sample = |idx: isize| line[map_idx(idx, n, mode)];
    for t in start_in..=end_in {
        let v = sample(t);
        if want_max {
            while let Some(&(_, back)) = deque.back() {
                if back <= v {
                    deque.pop_back();
                } else {
                    break;
                }
            }
        } else {
            while let Some(&(_, back)) = deque.back() {
                if back >= v {
                    deque.pop_back();
                } else {
                    break;
                }
            }
        }
        deque.push_back((t, v));
        let left_bound = t - win + 1;
        while let Some(&(front_t, _)) = deque.front() {
            if front_t < left_bound {
                deque.pop_front();
            } else {
                break;
            }
        }
        let out_i = t - half_hi;
        if out_i >= 0 && out_i < n as isize {
            out[out_i as usize] = deque.front().map(|&(_, fv)| fv).unwrap_or(v);
        }
    }
}

fn minmax_filter_2d(
    src: &[f32],
    w: usize,
    h: usize,
    wy: usize,
    wx: usize,
    want_max: bool,
    mode: BoundaryMode,
) -> Vec<f32> {
    minmax_filter_2d_with_origin(src, w, h, (wy, wx), want_max, mode, 0)
}

fn minmax_filter_2d_with_origin(
    src: &[f32],
    w: usize,
    h: usize,
    (wy, wx): (usize, usize),
    want_max: bool,
    mode: BoundaryMode,
    origin: isize,
) -> Vec<f32> {
    if w == 0 || h == 0 {
        return Vec::new();
    }
    let mut tmp = vec![0f32; w * h];
    let src_p = SendPtr(src.as_ptr());
    tmp.par_chunks_mut(w).enumerate().for_each_init(
        || VecDeque::with_capacity(wx.max(16) + 2),
        |dq, (y, out_row)| {
            let in_row = unsafe { std::slice::from_raw_parts((*src_p).add(y * w), w) };
            minmax_1d_line(in_row, out_row, wx.max(1), want_max, mode, origin, dq);
        },
    );

    let mut dst = vec![0f32; w * h];
    let tmp_p = SendPtr(tmp.as_ptr());
    let dst_p = SendPtr(dst.as_mut_ptr());
    // 按列条带并行，减少 cache miss 与分配
    let strip = 64usize;
    let n_strips = w.div_ceil(strip);
    (0..n_strips).into_par_iter().for_each_init(
        || (VecDeque::with_capacity(wy.max(16) + 2), vec![0f32; h], vec![0f32; h]),
        |(dq, col_in, col_out), si| {
            let x0 = si * strip;
            let x1 = (x0 + strip).min(w);
            let tp = *tmp_p;
            let dp = *dst_p;
            for x in x0..x1 {
                for (y, slot) in col_in.iter_mut().enumerate() {
                    *slot = unsafe { *tp.add(y * w + x) };
                }
                minmax_1d_line(col_in, col_out, wy.max(1), want_max, mode, origin, dq);
                for (y, &v) in col_out.iter().enumerate() {
                    unsafe {
                        *dp.add(y * w + x) = v;
                    }
                }
            }
        },
    );
    dst
}

/// 灰度开运算（精确对齐 `scipy.ndimage.grey_opening(z, size=(k, k))`，默认 `mode='reflect'`）。
/// 偶数核时 SciPy 腐蚀取 `origin=0` `[i-k/2, i+k/2-1]`、膨胀取 `origin=-1` `[i-k/2+1, i+k/2]` 以保持零漂移。
fn grey_opening_2d(src: &[f32], w: usize, h: usize, k: usize) -> Vec<f32> {
    let dil_origin = if k.is_multiple_of(2) { -1 } else { 0 };
    let er = minmax_filter_2d_with_origin(src, w, h, (k, k), false, BoundaryMode::Reflect, 0);
    minmax_filter_2d_with_origin(&er, w, h, (k, k), true, BoundaryMode::Reflect, dil_origin)
}

/// 灰度闭运算（精确对齐 `scipy.ndimage.grey_closing(z, size=(k, k))`，默认 `mode='reflect'`）。
/// 偶数核时 SciPy 膨胀取 `origin=-1`、腐蚀取 `origin=0` 以保持零漂移。
fn grey_closing_2d(src: &[f32], w: usize, h: usize, k: usize) -> Vec<f32> {
    let dil_origin = if k.is_multiple_of(2) { -1 } else { 0 };
    let di = minmax_filter_2d_with_origin(src, w, h, (k, k), true, BoundaryMode::Reflect, dil_origin);
    minmax_filter_2d_with_origin(&di, w, h, (k, k), false, BoundaryMode::Reflect, 0)
}

/// 分离式矩形均值滤波（精确对齐 `scipy.ndimage.uniform_filter(..., mode='nearest')`）。
fn uniform_filter_nearest_2d(src: &[f32], w: usize, h: usize, wy: usize, wx: usize) -> Vec<f32> {
    if w == 0 || h == 0 {
        return Vec::new();
    }
    let rx_lo = (wx / 2) as isize;
    let rx_hi = (wx - 1) as isize - rx_lo;
    let ry_lo = (wy / 2) as isize;
    let ry_hi = (wy - 1) as isize - ry_lo;
    let inv_wx = 1.0 / wx.max(1) as f64;
    let inv_wy = 1.0 / wy.max(1) as f64;

    let mut tmp = vec![0f32; w * h];
    let src_p = SendPtr(src.as_ptr());
    tmp.par_chunks_mut(w).enumerate().for_each_init(
        || vec![0f64; w + 1],
        |ps, (y, row)| {
            let sp = *src_p;
            let base = y * w;
            ps[0] = 0.0;
            for x in 0..w {
                ps[x + 1] = ps[x] + unsafe { *sp.add(base + x) } as f64;
            }
            let e_l = ps[1];
            let e_r = ps[w] - ps[w - 1];
            for (x, out) in row.iter_mut().enumerate() {
                let a = x as isize - rx_lo;
                let b = x as isize + rx_hi;
                let acl = a.clamp(0, w as isize - 1) as usize;
                let bcl = b.clamp(0, w as isize - 1) as usize;
                let mut sum = ps[bcl + 1] - ps[acl];
                if a < 0 {
                    sum += e_l * (-a) as f64;
                }
                if b >= w as isize {
                    sum += e_r * (b - w as isize + 1) as f64;
                }
                *out = (sum * inv_wx) as f32;
            }
        },
    );

    let mut dst = vec![0f32; w * h];
    let tmp_p = SendPtr(tmp.as_ptr());
    let dst_p = SendPtr(dst.as_mut_ptr());
    let strip = 64usize;
    let n_strips = w.div_ceil(strip);
    (0..n_strips).into_par_iter().for_each_init(
        || vec![0f64; h + 1],
        |ps, si| {
            let x0 = si * strip;
            let x1 = (x0 + strip).min(w);
            let tp = *tmp_p;
            let dp = *dst_p;
            for x in x0..x1 {
                ps[0] = 0.0;
                for y in 0..h {
                    ps[y + 1] = ps[y] + unsafe { *tp.add(y * w + x) } as f64;
                }
                let e_t = ps[1];
                let e_b = ps[h] - ps[h - 1];
                for y in 0..h {
                    let a = y as isize - ry_lo;
                    let b = y as isize + ry_hi;
                    let acl = a.clamp(0, h as isize - 1) as usize;
                    let bcl = b.clamp(0, h as isize - 1) as usize;
                    let mut sum = ps[bcl + 1] - ps[acl];
                    if a < 0 {
                        sum += e_t * (-a) as f64;
                    }
                    if b >= h as isize {
                        sum += e_b * (b - h as isize + 1) as f64;
                    }
                    unsafe {
                        *dp.add(y * w + x) = (sum * inv_wy) as f32;
                    }
                }
            }
        },
    );
    dst
}

/// 各向异性坡度（度），精确对齐 `np.gradient(z, py, px)`。
pub(crate) fn slope_deg_anisotropic(z: &[f32], w: usize, h: usize, py: f64, px: f64) -> Vec<f32> {
    if w < 2 || h < 2 {
        return vec![0f32; w * h];
    }
    let py_f = py as f32;
    let px_f = px as f32;
    let two_py = 2.0 * py_f;
    let two_px = 2.0 * px_f;
    let zp = SendPtr(z.as_ptr());
    let mut out = vec![0f32; w * h];
    out.par_chunks_mut(w).enumerate().for_each(|(y, row)| {
        let p = *zp;
        let at = |xx: usize, yy: usize| -> f32 { unsafe { *p.add(yy * w + xx) } };
        for (x, cell) in row.iter_mut().enumerate() {
            let gy = if y == 0 {
                (at(x, 1) - at(x, 0)) / py_f
            } else if y == h - 1 {
                (at(x, h - 1) - at(x, h - 2)) / py_f
            } else {
                (at(x, y + 1) - at(x, y - 1)) / two_py
            };
            let gx = if x == 0 {
                (at(1, y) - at(0, y)) / px_f
            } else if x == w - 1 {
                (at(w - 1, y) - at(w - 2, y)) / px_f
            } else {
                (at(x + 1, y) - at(x - 1, y)) / two_px
            };
            *cell = gx.hypot(gy).atan().to_degrees();
        }
    });
    out
}

/// 精确 2D 各向异性欧氏距离变换（Meijster/Felzenszwalb-Huttenlocher `f64` 下包络）。
/// 返回 `foreground[i] == true` 像元到最近 `foreground == false` 像元的米制距离（与 `scipy.ndimage.distance_transform_edt(fg, sampling=(sy, sx))` 一致）。
fn edt_sampling(
    foreground: &[bool],
    w: usize,
    h: usize,
    sy: f64,
    sx: f64,
) -> (Vec<f64>, Option<Vec<u32>>) {
    edt_sampling_impl(foreground, w, h, sy, sx, false)
}

fn edt_sampling_with_indices(
    foreground: &[bool],
    w: usize,
    h: usize,
    sy: f64,
    sx: f64,
) -> (Vec<f64>, Vec<u32>) {
    let (d, idx) = edt_sampling_impl(foreground, w, h, sy, sx, true);
    (d, idx.unwrap())
}

fn edt_sampling_impl(
    foreground: &[bool],
    w: usize,
    h: usize,
    sy: f64,
    sx: f64,
    need_idx: bool,
) -> (Vec<f64>, Option<Vec<u32>>) {
    let n = w * h;
    if n == 0 {
        return (Vec::new(), need_idx.then_some(Vec::new()));
    }
    let has_zero = foreground.iter().any(|&b| !b);
    if !has_zero {
        return (
            vec![f64::INFINITY; n],
            need_idx.then_some(vec![0u32; n]),
        );
    }
    let inf = 1e30_f64;
    let sy2 = sy * sy;
    let sx2 = sx * sx;
    // Pass 1: 列向到最近 false 的平方距离 (米^2)
    let mut g_sq = vec![inf; n];
    let mut col_src = if need_idx { vec![0u32; n] } else { Vec::new() };
    for x in 0..w {
        let mut last_y: isize = -1;
        for y in 0..h {
            let i = y * w + x;
            if !foreground[i] {
                last_y = y as isize;
                g_sq[i] = 0.0;
                if need_idx {
                    col_src[i] = i as u32;
                }
            } else if last_y >= 0 {
                let dy = (y as isize - last_y) as f64;
                g_sq[i] = dy * dy * sy2;
                if need_idx {
                    col_src[i] = (last_y as usize * w + x) as u32;
                }
            }
        }
        last_y = -1;
        for y in (0..h).rev() {
            let i = y * w + x;
            if !foreground[i] {
                last_y = y as isize;
            } else if last_y >= 0 {
                let dy = (last_y - y as isize) as f64;
                let d2 = dy * dy * sy2;
                if d2 < g_sq[i] {
                    g_sq[i] = d2;
                    if need_idx {
                        col_src[i] = (last_y as usize * w + x) as u32;
                    }
                }
            }
        }
    }

    // Pass 2: 行向 f64 抛物线下包络
    let mut dist = vec![0f64; n];
    let mut best_idx = if need_idx { vec![0u32; n] } else { Vec::new() };
    let mut v = vec![0usize; w];
    let mut z = vec![0f64; w + 1];
    for y in 0..h {
        let row = y * w;
        let mut k = 0usize;
        let mut started = false;
        for x in 0..w {
            let fx = g_sq[row + x];
            if fx >= inf * 0.5 {
                continue;
            }
            if !started {
                v[0] = x;
                z[0] = f64::NEG_INFINITY;
                z[1] = f64::INFINITY;
                k = 0;
                started = true;
                continue;
            }
            let xf = x as f64;
            let mut s;
            loop {
                let q = v[k];
                let qf = q as f64;
                let fq = g_sq[row + q];
                s = ((fx + xf * xf * sx2) - (fq + qf * qf * sx2)) / (2.0 * (xf - qf) * sx2);
                if k > 0 && s <= z[k] {
                    k -= 1;
                } else {
                    break;
                }
            }
            k += 1;
            v[k] = x;
            z[k] = s;
            z[k + 1] = f64::INFINITY;
        }
        let mut qi = 0usize;
        for x in 0..w {
            while z[qi + 1] < x as f64 {
                qi += 1;
            }
            let c = v[qi];
            let dx = x as f64 - c as f64;
            dist[row + x] = (dx * dx * sx2 + g_sq[row + c]).sqrt();
            if need_idx {
                best_idx[row + x] = col_src[row + c];
            }
        }
    }
    (dist, need_idx.then_some(best_idx))
}

fn fill_nodata_nearest(arr: &[f32], valid: &[bool], w: usize, h: usize) -> Vec<f32> {
    if valid.iter().all(|&b| b) {
        return arr.to_vec();
    }
    if !valid.iter().any(|&b| b) {
        return vec![0f32; arr.len()];
    }
    let invalid: Vec<bool> = valid.iter().map(|&b| !b).collect();
    let (_, idx) = edt_sampling_with_indices(&invalid, w, h, 1.0, 1.0);
    arr.iter()
        .enumerate()
        .map(|(i, &v)| if valid[i] { v } else { arr[idx[i] as usize] })
        .collect()
}

pub(crate) fn compute_coarse_factor(px: f64, py: f64, rows: usize, cols: usize) -> usize {
    let dem_res = (px * py).sqrt();
    let target = if dem_res <= 30.0 {
        60.0
    } else {
        60.0_f64.max(dem_res)
    };
    let mut factor = round_even_usize(target / dem_res.max(1e-6)).max(1);
    while factor > 1 && (rows / factor < 4 || cols / factor < 4) {
        factor -= 1;
    }
    factor
}

fn downsample_block_mean_f32(arr: &[f32], w: usize, h: usize, factor: usize) -> (Vec<f32>, usize, usize) {
    if factor <= 1 {
        return (arr.to_vec(), w, h);
    }
    let ch = h.div_ceil(factor).max(1);
    let cw = w.div_ceil(factor).max(1);
    let inv = 1.0 / (factor * factor) as f32;
    let mut out = vec![0f32; ch * cw];
    let ap = SendPtr(arr.as_ptr());
    out.par_chunks_mut(cw).enumerate().for_each(|(cy, row)| {
        let p = *ap;
        let r0 = cy * factor;
        for (cx, cell) in row.iter_mut().enumerate() {
            let c0 = cx * factor;
            let mut sum = 0f32;
            for dy in 0..factor {
                let yy = (r0 + dy).min(h - 1) * w;
                for dx in 0..factor {
                    let xx = (c0 + dx).min(w - 1);
                    sum += unsafe { *p.add(yy + xx) };
                }
            }
            *cell = sum * inv;
        }
    });
    (out, cw, ch)
}

fn downsample_block_mean_bool(arr: &[bool], w: usize, h: usize, factor: usize) -> Vec<bool> {
    if factor <= 1 {
        return arr.to_vec();
    }
    let ch = h.div_ceil(factor).max(1);
    let cw = w.div_ceil(factor).max(1);
    let half = 0.5 * (factor * factor) as f32;
    let mut out = vec![false; ch * cw];
    let ap = SendPtr(arr.as_ptr());
    out.par_chunks_mut(cw).enumerate().for_each(|(cy, row)| {
        let p = *ap;
        let r0 = cy * factor;
        for (cx, cell) in row.iter_mut().enumerate() {
            let c0 = cx * factor;
            let mut cnt = 0usize;
            for dy in 0..factor {
                let yy = (r0 + dy).min(h - 1) * w;
                for dx in 0..factor {
                    let xx = (c0 + dx).min(w - 1);
                    if unsafe { *p.add(yy + xx) } {
                        cnt += 1;
                    }
                }
            }
            *cell = (cnt as f32) > half;
        }
    });
    out
}

/// 流式分块 NaN 感知均值降采样（超大 5 m DEM 零全幅拷贝）。
fn downsample_block_mean_valid(
    z_m: &[f32],
    valid: &[bool],
    w: usize,
    h: usize,
    factor: usize,
) -> (Vec<f32>, Vec<bool>, usize, usize) {
    if factor <= 1 {
        return (z_m.to_vec(), valid.to_vec(), w, h);
    }
    let ch = h.div_ceil(factor).max(1);
    let cw = w.div_ceil(factor).max(1);
    let half = 0.5 * (factor * factor) as f32;
    let mut z_out = vec![f32::NAN; ch * cw];
    let mut v_out = vec![false; ch * cw];
    let zp = SendPtr(z_m.as_ptr());
    let vp = SendPtr(valid.as_ptr());
    z_out
        .par_chunks_mut(cw)
        .zip(v_out.par_chunks_mut(cw))
        .enumerate()
        .for_each(|(cy, (zr, vr))| {
            let zptr = *zp;
            let vptr = *vp;
            let r0 = cy * factor;
            for cx in 0..cw {
                let c0 = cx * factor;
                let mut cnt = 0i32;
                let mut sum = 0f32;
                for dy in 0..factor {
                    let yy = (r0 + dy).min(h - 1) * w;
                    for dx in 0..factor {
                        let xx = (c0 + dx).min(w - 1);
                        let i = yy + xx;
                        if unsafe { *vptr.add(i) } {
                            cnt += 1;
                            sum += unsafe { *zptr.add(i) };
                        }
                    }
                }
                vr[cx] = (cnt as f32) > half;
                zr[cx] = if cnt > 0 { sum / cnt as f32 } else { f32::NAN };
            }
        });
    (z_out, v_out, cw, ch)
}

/// 基于像元中心坐标的双线性重采样（平移同相，含 `factor == 2` 精确切片快路径）。
fn resize_bilinear(
    arr: &[f32],
    sw: usize,
    sh: usize,
    tw: usize,
    th: usize,
    factor: Option<usize>,
) -> Vec<f32> {
    if sw == tw && sh == th {
        return arr.to_vec();
    }
    if sw == 0 || sh == 0 || tw == 0 || th == 0 {
        return vec![0f32; tw * th];
    }

    if let Some(2) = factor {
        let n_even = tw.div_ceil(2);
        let n_odd = tw / 2;
        let m_even = th.div_ceil(2);
        let m_odd = th / 2;
        if sh >= 2 && sw >= 2 && n_even <= sw && n_odd <= sw && m_even <= sh && m_odd <= sh {
            let mut tmp = vec![0f32; sh * tw];
            for y in 0..sh {
                let sr = &arr[y * sw..(y + 1) * sw];
                let tr = &mut tmp[y * tw..(y + 1) * tw];
                tr[0] = sr[0];
                for k in 1..n_even {
                    tr[2 * k] = 0.75 * sr[k] + 0.25 * sr[k - 1];
                }
                if n_odd > 0 {
                    if n_odd < sw {
                        for k in 0..n_odd {
                            tr[2 * k + 1] = 0.75 * sr[k] + 0.25 * sr[k + 1];
                        }
                    } else {
                        for k in 0..(sw - 1) {
                            tr[2 * k + 1] = 0.75 * sr[k] + 0.25 * sr[k + 1];
                        }
                        tr[2 * sw - 1] = sr[sw - 1];
                    }
                }
            }
            let mut out = vec![0f32; th * tw];
            out[..tw].copy_from_slice(&tmp[..tw]);
            for k in 1..m_even {
                let dst = &mut out[2 * k * tw..(2 * k + 1) * tw];
                let r1 = &tmp[k * tw..(k + 1) * tw];
                let r0 = &tmp[(k - 1) * tw..k * tw];
                for x in 0..tw {
                    dst[x] = 0.75 * r1[x] + 0.25 * r0[x];
                }
            }
            if m_odd > 0 {
                if m_odd < sh {
                    for k in 0..m_odd {
                        let dst = &mut out[(2 * k + 1) * tw..(2 * k + 2) * tw];
                        let r0 = &tmp[k * tw..(k + 1) * tw];
                        let r1 = &tmp[(k + 1) * tw..(k + 2) * tw];
                        for x in 0..tw {
                            dst[x] = 0.75 * r0[x] + 0.25 * r1[x];
                        }
                    }
                } else {
                    for k in 0..(sh - 1) {
                        let dst = &mut out[(2 * k + 1) * tw..(2 * k + 2) * tw];
                        let r0 = &tmp[k * tw..(k + 1) * tw];
                        let r1 = &tmp[(k + 1) * tw..(k + 2) * tw];
                        for x in 0..tw {
                            dst[x] = 0.75 * r0[x] + 0.25 * r1[x];
                        }
                    }
                    out[(2 * sh - 1) * tw..2 * sh * tw]
                        .copy_from_slice(&tmp[(sh - 1) * tw..sh * tw]);
                }
            }
            return out;
        }
    }

    let (fy, fx) = match factor {
        Some(f) if f > 1 => (f as f32, f as f32),
        _ => (th as f32 / sh as f32, tw as f32 / sw as f32),
    };
    let mut cx_map = Vec::with_capacity(tw);
    for x in 0..tw {
        let cx = ((x as f32 + 0.5) / fx - 0.5).clamp(0.0, (sw - 1) as f32);
        let x0 = cx.floor() as usize;
        let x1 = (x0 + 1).min(sw - 1);
        let wx = cx - x0 as f32;
        cx_map.push((x0, x1, wx));
    }
    let mut tmp = vec![0f32; sh * tw];
    for y in 0..sh {
        let sr = &arr[y * sw..(y + 1) * sw];
        let tr = &mut tmp[y * tw..(y + 1) * tw];
        for (x, &(x0, x1, wx)) in cx_map.iter().enumerate() {
            tr[x] = sr[x0] * (1.0 - wx) + sr[x1] * wx;
        }
    }
    let mut out = vec![0f32; th * tw];
    for y in 0..th {
        let cy = ((y as f32 + 0.5) / fy - 0.5).clamp(0.0, (sh - 1) as f32);
        let y0 = cy.floor() as usize;
        let y1 = (y0 + 1).min(sh - 1);
        let wy = cy - y0 as f32;
        let r0 = &tmp[y0 * tw..(y0 + 1) * tw];
        let r1 = &tmp[y1 * tw..(y1 + 1) * tw];
        let dr = &mut out[y * tw..(y + 1) * tw];
        for x in 0..tw {
            dr[x] = r0[x] * (1.0 - wy) + r1[x] * wy;
        }
    }
    out
}

fn sample_bilinear_at_point(arr_w: &[f32], sw: usize, sh: usize, row: usize, col: usize, factor: usize) -> f32 {
    if sw == 0 || sh == 0 {
        return 0.0;
    }
    let f = factor.max(1) as f32;
    let cy = ((row as f32 + 0.5) / f - 0.5).clamp(0.0, (sh - 1) as f32);
    let cx = ((col as f32 + 0.5) / f - 0.5).clamp(0.0, (sw - 1) as f32);
    let y0 = cy.floor() as usize;
    let y1 = (y0 + 1).min(sh - 1);
    let wy = cy - y0 as f32;
    let x0 = cx.floor() as usize;
    let x1 = (x0 + 1).min(sw - 1);
    let wx = cx - x0 as f32;
    let v00 = arr_w[y0 * sw + x0];
    let v01 = arr_w[y0 * sw + x1];
    let v10 = arr_w[y1 * sw + x0];
    let v11 = arr_w[y1 * sw + x1];
    (1.0 - wy) * ((1.0 - wx) * v00 + wx * v01) + wy * ((1.0 - wx) * v10 + wx * v11)
}

fn resize_nearest_u8(arr: &[u8], sw: usize, sh: usize, tw: usize, th: usize, factor: Option<usize>) -> Vec<u8> {
    if sw == tw && sh == th {
        return arr.to_vec();
    }
    if sw == 0 || sh == 0 || tw == 0 || th == 0 {
        return vec![0u8; tw * th];
    }
    let mut out = vec![0u8; tw * th];
    let ap = SendPtr(arr.as_ptr());
    out.par_chunks_mut(tw).enumerate().for_each(|(y, row)| {
        let p = *ap;
        let sy = match factor {
            Some(f) if f > 1 => (y / f).min(sh - 1),
            _ => (((y as f64 + 0.5) * (sh as f64 / th as f64)).floor() as isize)
                .clamp(0, sh as isize - 1) as usize,
        };
        let sr = sy * sw;
        for (x, cell) in row.iter_mut().enumerate() {
            let sx = match factor {
                Some(f) if f > 1 => (x / f).min(sw - 1),
                _ => (((x as f64 + 0.5) * (sw as f64 / tw as f64)).floor() as isize)
                    .clamp(0, sw as isize - 1) as usize,
            };
            *cell = unsafe { *p.add(sr + sx) };
        }
    });
    out
}

// =============================================================================
// 形态学、连通标记与域内正则化
// =============================================================================

fn dilate8_bool(mask: &[bool], w: usize, h: usize) -> Vec<bool> {
    let mut out = vec![false; w * h];
    let mp = SendPtr(mask.as_ptr());
    out.par_chunks_mut(w).enumerate().for_each(|(y, row)| {
        let p = *mp;
        let y0 = y.saturating_sub(1);
        let y1 = (y + 1).min(h - 1);
        for (x, cell) in row.iter_mut().enumerate() {
            let x0 = x.saturating_sub(1);
            let x1 = (x + 1).min(w - 1);
            let mut hit = false;
            'l: for yy in y0..=y1 {
                let off = yy * w;
                for xx in x0..=x1 {
                    if unsafe { *p.add(off + xx) } {
                        hit = true;
                        break 'l;
                    }
                }
            }
            *cell = hit;
        }
    });
    out
}

/// 8-连通二值腐蚀（对齐 `scipy.ndimage.binary_erosion(m, np.ones((3,3)), border_value=0)`）。
fn binary_erosion_8(mask: &[bool], w: usize, h: usize) -> Vec<bool> {
    let mut out = vec![false; w * h];
    if w < 3 || h < 3 {
        return out;
    }
    for y in 1..(h - 1) {
        let r0 = (y - 1) * w;
        let r1 = y * w;
        let r2 = (y + 1) * w;
        for x in 1..(w - 1) {
            out[r1 + x] = mask[r0 + x - 1]
                && mask[r0 + x]
                && mask[r0 + x + 1]
                && mask[r1 + x - 1]
                && mask[r1 + x]
                && mask[r1 + x + 1]
                && mask[r2 + x - 1]
                && mask[r2 + x]
                && mask[r2 + x + 1];
        }
    }
    out
}

/// 8-连通二值开运算（对齐 `scipy.ndimage.binary_opening(m, np.ones((3,3)))`）。
fn binary_opening_8(mask: &[bool], w: usize, h: usize) -> Vec<bool> {
    let e = binary_erosion_8(mask, w, h);
    dilate8_bool(&e, w, h)
}

/// 4-连通孔洞填充（对齐 `scipy.ndimage.binary_fill_holes`）。
fn binary_fill_holes_4(mask: &[bool], w: usize, h: usize) -> Vec<bool> {
    let n = w * h;
    let mut exterior = vec![false; n];
    let mut stack = Vec::new();
    for x in 0..w {
        for &y in &[0usize, h.saturating_sub(1)] {
            let i = y * w + x;
            if !mask[i] && !exterior[i] {
                exterior[i] = true;
                stack.push(i);
            }
        }
    }
    for y in 0..h {
        for &x in &[0usize, w.saturating_sub(1)] {
            let i = y * w + x;
            if !mask[i] && !exterior[i] {
                exterior[i] = true;
                stack.push(i);
            }
        }
    }
    while let Some(i) = stack.pop() {
        let x = i % w;
        let y = i / w;
        if x > 0 && !mask[i - 1] && !exterior[i - 1] {
            exterior[i - 1] = true;
            stack.push(i - 1);
        }
        if x + 1 < w && !mask[i + 1] && !exterior[i + 1] {
            exterior[i + 1] = true;
            stack.push(i + 1);
        }
        if y > 0 && !mask[i - w] && !exterior[i - w] {
            exterior[i - w] = true;
            stack.push(i - w);
        }
        if y + 1 < h && !mask[i + w] && !exterior[i + w] {
            exterior[i + w] = true;
            stack.push(i + w);
        }
    }
    exterior.into_iter().map(|ext| !ext).collect()
}

fn label_4(mask: &[bool], w: usize, h: usize) -> (Vec<u32>, usize) {
    let n = w * h;
    let mut lbl = vec![0u32; n];
    let mut cur = 0u32;
    let mut stack = Vec::new();
    for s in 0..n {
        if !mask[s] || lbl[s] != 0 {
            continue;
        }
        cur += 1;
        lbl[s] = cur;
        stack.push(s);
        while let Some(i) = stack.pop() {
            let x = i % w;
            let y = i / w;
            if x > 0 && mask[i - 1] && lbl[i - 1] == 0 {
                lbl[i - 1] = cur;
                stack.push(i - 1);
            }
            if x + 1 < w && mask[i + 1] && lbl[i + 1] == 0 {
                lbl[i + 1] = cur;
                stack.push(i + 1);
            }
            if y > 0 && mask[i - w] && lbl[i - w] == 0 {
                lbl[i - w] = cur;
                stack.push(i - w);
            }
            if y + 1 < h && mask[i + w] && lbl[i + w] == 0 {
                lbl[i + w] = cur;
                stack.push(i + w);
            }
        }
    }
    (lbl, cur as usize)
}

/// 域内独立 5×5 / 3×3 整型众数平滑（零跨界污染，原地更新 cls_map）。
fn majority_smooth_in_domain(
    cls_map: &mut [u8],
    domain: &[bool],
    allowed_codes: &[u8],
    w: usize,
    h: usize,
    size: usize,
) {
    if !domain.iter().any(|&b| b) || w == 0 || h == 0 {
        return;
    }
    let n = w * h;
    let half = (size / 2) as isize;
    let mid_idx = allowed_codes.len() / 2;

    let cp = SendPtr(cls_map.as_ptr());
    let dp = SendPtr(domain.as_ptr());

    let counts_per_code: Vec<Vec<u16>> = allowed_codes
        .par_iter()
        .map(|&code| {
            let mut sx = vec![0u16; n];
            sx.par_chunks_mut(w).enumerate().for_each(|(y, out_row)| {
                let cptr = *cp;
                let dptr = *dp;
                let off = y * w;
                let mut sum = 0u16;
                for k in -half..=half {
                    let xx = nearest_index(k, w);
                    if unsafe { *dptr.add(off + xx) && *cptr.add(off + xx) == code } {
                        sum += 1;
                    }
                }
                out_row[0] = sum;
                for (x, slot) in out_row.iter_mut().enumerate().take(w).skip(1) {
                    let add_x = nearest_index(x as isize + half, w);
                    let rem_x = nearest_index(x as isize - half - 1, w);
                    if unsafe { *dptr.add(off + add_x) && *cptr.add(off + add_x) == code } {
                        sum += 1;
                    }
                    if unsafe { *dptr.add(off + rem_x) && *cptr.add(off + rem_x) == code } {
                        sum -= 1;
                    }
                    *slot = sum;
                }
            });
            let mut sxy = vec![0u16; n];
            let sxp = SendPtr(sx.as_ptr());
            let sxyp = SendPtr(sxy.as_mut_ptr());
            let strip = 64usize;
            let n_strips = w.div_ceil(strip);
            (0..n_strips).into_par_iter().for_each(|si| {
                let x0 = si * strip;
                let x1 = (x0 + strip).min(w);
                let sp = *sxp;
                let op = *sxyp;
                for x in x0..x1 {
                    let mut sum = 0u16;
                    for k in -half..=half {
                        let yy = nearest_index(k, h);
                        sum += unsafe { *sp.add(yy * w + x) };
                    }
                    unsafe {
                        *op.add(x) = sum;
                    }
                    for y in 1..h {
                        let add_y = nearest_index(y as isize + half, h);
                        let rem_y = nearest_index(y as isize - half - 1, h);
                        sum = sum + unsafe { *sp.add(add_y * w + x) }
                            - unsafe { *sp.add(rem_y * w + x) };
                        unsafe {
                            *op.add(y * w + x) = sum;
                        }
                    }
                }
            });
            sxy
        })
        .collect();

    cls_map
        .par_iter_mut()
        .zip(domain.par_iter())
        .enumerate()
        .for_each(|(i, (dst, &in_dom))| {
            if !in_dom {
                return;
            }
            let mut best_sc = (counts_per_code[0][i] << 1) + u16::from(0 == mid_idx);
            let mut best_code = allowed_codes[0];
            for (idx, &code) in allowed_codes.iter().enumerate().skip(1) {
                let sc = (counts_per_code[idx][i] << 1) + u16::from(idx == mid_idx);
                if sc > best_sc {
                    best_sc = sc;
                    best_code = code;
                }
            }
            *dst = best_code;
        });
}

/// 域内独立小碎斑消除（4-连通标记 + 稀疏波前邻接众数吸收，绝不跨界）。
fn absorb_small_patches_in_domain(
    cls_map: &mut [u8],
    domain: &[bool],
    allowed_codes: &[u8],
    w: usize,
    h: usize,
    min_px: usize,
) {
    if min_px <= 1 || !domain.iter().any(|&b| b) {
        return;
    }
    let n = w * h;
    let cp = SendPtr(cls_map.as_ptr());
    let dp = SendPtr(domain.as_ptr());
    let masks: Vec<Option<Vec<bool>>> = allowed_codes
        .par_iter()
        .map(|&code| {
            let mut cmask = vec![false; n];
            let mut any = false;
            for (i, slot) in cmask.iter_mut().enumerate() {
                let hit = unsafe { *dp.add(i) && *cp.add(i) == code };
                if hit {
                    *slot = true;
                    any = true;
                }
            }
            if !any {
                return None;
            }
            let (lbl, n_comp) = label_4(&cmask, w, h);
            if n_comp == 0 {
                return None;
            }
            let mut counts = vec![0usize; n_comp + 1];
            for &id in &lbl {
                counts[id as usize] += 1;
            }
            let mut any_small = false;
            let mut is_small = vec![false; n_comp + 1];
            for id in 1..=n_comp {
                if counts[id] > 0 && counts[id] < min_px {
                    is_small[id] = true;
                    any_small = true;
                }
            }
            if !any_small {
                return None;
            }
            Some(lbl.into_iter().map(|id| is_small[id as usize]).collect())
        })
        .collect();

    let mut small_mask = vec![false; n];
    let mut any_small = false;
    for m in masks.into_iter().flatten() {
        for (s, b) in small_mask.iter_mut().zip(m.into_iter()) {
            if b {
                *s = true;
                any_small = true;
            }
        }
    }
    if !any_small {
        return;
    }
    let mut resolved: Vec<bool> = (0..n).map(|i| domain[i] && !small_mask[i]).collect();
    if !resolved.iter().any(|&b| b) {
        return;
    }

    let mut active: Vec<usize> = (0..n).filter(|&i| small_mask[i]).collect();
    let mid_code = allowed_codes[allowed_codes.len() / 2];
    let max_steps = 32usize.min((min_px + 4).max(8));
    for _ in 0..max_steps {
        if active.is_empty() {
            break;
        }
        let mut updates: Vec<(usize, u8)> = Vec::new();
        let mut remaining: Vec<usize> = Vec::new();
        for i in active {
            let x = i % w;
            let y = i / w;
            let mut nb = [0u8; 4];
            if y > 0 && resolved[i - w] {
                nb[0] = cls_map[i - w];
            }
            if y + 1 < h && resolved[i + w] {
                nb[1] = cls_map[i + w];
            }
            if x > 0 && resolved[i - 1] {
                nb[2] = cls_map[i - 1];
            }
            if x + 1 < w && resolved[i + 1] {
                nb[3] = cls_map[i + 1];
            }
            if nb[0] == 0 && nb[1] == 0 && nb[2] == 0 && nb[3] == 0 {
                remaining.push(i);
                continue;
            }
            let mut best_sc = 0u8;
            let mut best_cd = 0u8;
            for &code in allowed_codes {
                let cnt = nb.iter().filter(|&&c| c == code).count() as u8;
                let sc = (cnt << 1) + u8::from(code == mid_code);
                if cnt > 0 && sc > best_sc {
                    best_sc = sc;
                    best_cd = code;
                }
            }
            updates.push((i, best_cd));
        }
        if updates.is_empty() {
            active = remaining;
            break;
        }
        for (i, cd) in updates {
            cls_map[i] = cd;
            resolved[i] = true;
        }
        active = remaining;
    }

    if !active.is_empty() {
        let unresolved: Vec<bool> = resolved.iter().map(|&b| !b).collect();
        let (_, idx) = edt_sampling_with_indices(&unresolved, w, h, 1.0, 1.0);
        for i in active {
            cls_map[i] = cls_map[idx[i] as usize];
        }
    }
}

/// 精确对齐 `numpy.percentile(sorted_slice, q)`（默认 linear 插值）。
fn percentile_linear(vals: &mut [f32], q_pct: f64) -> f64 {
    vals.sort_by(|a, b| a.total_cmp(b));
    let n = vals.len();
    if n == 0 {
        return f64::NAN;
    }
    if n == 1 {
        return vals[0] as f64;
    }
    let pos = (q_pct / 100.0) * (n - 1) as f64;
    let lo = pos.floor() as usize;
    let hi = (lo + 1).min(n - 1);
    let frac = pos - lo as f64;
    vals[lo] as f64 * (1.0 - frac) + vals[hi] as f64 * frac
}

fn median_f32(vals: &mut [f32]) -> f64 {
    percentile_linear(vals, 50.0)
}

// =============================================================================
// Level-1B：山地对象级盆地提取（Proto-B v2.1 强判据 + 窄臂剪除）
// =============================================================================

/// 解 3×3 线性方程组 A * x = b（f64 列主元高斯消元）。
fn solve_3x3(mut a: [[f64; 3]; 3], mut b: [f64; 3]) -> Option<[f64; 3]> {
    for col in 0..3 {
        let mut piv = col;
        let mut best = a[col][col].abs();
        for (r, row) in a.iter().enumerate().skip(col + 1) {
            let v = row[col].abs();
            if v > best {
                best = v;
                piv = r;
            }
        }
        if best < 1e-18 {
            return None;
        }
        if piv != col {
            a.swap(col, piv);
            b.swap(col, piv);
        }
        let diag = a[col][col];
        let piv_row = a[col];
        let piv_b = b[col];
        for (row, rhs) in a.iter_mut().skip(col + 1).zip(b.iter_mut().skip(col + 1)) {
            let factor = row[col] / diag;
            row[col] = 0.0;
            for (cell, &pv) in row.iter_mut().skip(col + 1).zip(piv_row.iter().skip(col + 1)) {
                *cell -= factor * pv;
            }
            *rhs -= factor * piv_b;
        }
    }
    let mut x = [0.0f64; 3];
    for r in (0..3).rev() {
        let mut s = b[r];
        for c in (r + 1)..3 {
            s -= a[r][c] * x[c];
        }
        x[r] = s / a[r][r];
    }
    Some(x)
}

#[allow(clippy::too_many_arguments)]
pub fn extract_mountain_basins(
    z: &[f32],
    slope: &[f32],
    h_rel: &[f32],
    tpi1800: &[f32],
    is_mtn: &[bool],
    valid: &[bool],
    wb: usize,
    hb: usize,
    px_m: f64,
    py_m: f64,
    basin_min_ha: f64,
    basin_min_width_m: f64,
    floor_slope_deg: f64,
    rim_rise_m: f64,
    max_inner_relief_m: f64,
    wide_valley_min_width_m: f64,
) -> (Vec<u8>, BasinStats) {
    let n = wb * hb;
    let mut basin = vec![0u8; n];
    let mut stats = BasinStats {
        adaptive_r_ring_range_m: [600.0, 2500.0],
        ..Default::default()
    };
    if hb < 3 || wb < 3 {
        return (basin, stats);
    }
    let px_area_m2 = px_m * py_m;
    let px_area_ha = px_area_m2 / 10_000.0;

    let mut domain = vec![false; n];
    let mut floor = vec![false; n];
    let mut any_floor = false;
    for i in 0..n {
        let dom = is_mtn[i] && valid[i] && h_rel[i] <= 0.55 && tpi1800[i] <= 10.0;
        domain[i] = dom;
        if dom && slope[i] <= floor_slope_deg as f32 && h_rel[i] <= 0.42 && tpi1800[i] <= 8.0 {
            floor[i] = true;
            any_floor = true;
        }
    }
    if !any_floor {
        return (basin, stats);
    }

    // 禁止闭运算与全量 binary_fill_holes；3×3 开运算切断窄喉，不设“为空则回退”分支
    let opened = binary_opening_8(&floor, wb, hb);
    any_floor = false;
    for i in 0..n {
        floor[i] = opened[i] && domain[i];
        if floor[i] {
            any_floor = true;
        }
    }
    if !any_floor {
        return (basin, stats);
    }

    // 仅填补面积 < 2.0 ha 的内部小孔（4 邻域）
    let filled = binary_fill_holes_4(&floor, wb, hb);
    let mut holes = vec![false; n];
    let mut any_hole = false;
    for i in 0..n {
        if filled[i] && !floor[i] {
            holes[i] = true;
            any_hole = true;
        }
    }
    if any_hole {
        let (hlbl, hn) = label_4(&holes, wb, hb);
        if hn > 0 {
            let mut hcnt = vec![0usize; hn + 1];
            for &id in &hlbl {
                if id > 0 {
                    hcnt[id as usize] += 1;
                }
            }
            for i in 0..n {
                let id = hlbl[i] as usize;
                if id > 0 && (hcnt[id] as f64 * px_area_ha) < 2.0 {
                    floor[i] = true;
                }
            }
        }
    }
    any_floor = false;
    for i in 0..n {
        floor[i] &= valid[i];
        if floor[i] {
            any_floor = true;
        }
    }
    if !any_floor {
        return (basin, stats);
    }

    // 4 邻域连通标记，过滤小于最小面积的组件
    let (lbl, n_comp) = label_4(&floor, wb, hb);
    if n_comp == 0 {
        return (basin, stats);
    }

    let mut comp_counts = vec![0usize; n_comp + 1];
    let mut bbox = vec![(hb, 0usize, wb, 0usize); n_comp + 1]; // (r0, r1, c0, c1)
    for y in 0..hb {
        let off = y * wb;
        for x in 0..wb {
            let id = lbl[off + x] as usize;
            if id > 0 {
                comp_counts[id] += 1;
                let bb = &mut bbox[id];
                if y < bb.0 {
                    bb.0 = y;
                }
                if y + 1 > bb.1 {
                    bb.1 = y + 1;
                }
                if x < bb.2 {
                    bb.2 = x;
                }
                if x + 1 > bb.3 {
                    bb.3 = x + 1;
                }
            }
        }
    }

    let min_px = ((basin_min_ha / px_area_ha.max(1e-12)) - 1e-9).ceil() as usize;
    let mut small_mask = vec![false; n_comp + 1];
    let mut has_non_small = false;
    for id in 1..=n_comp {
        let cnt = comp_counts[id];
        if cnt < min_px || (cnt as f64 * px_area_ha) < basin_min_ha {
            small_mask[id] = true;
            stats.rejected.small += 1;
        } else {
            has_non_small = true;
        }
    }
    if !has_non_small {
        return (basin, stats);
    }

    // 全层趋势面（只算一次，σ = 300 m）：用于对象内部去趋势起伏判别
    let cell_m = (px_m * py_m).sqrt();
    let sig = 300.0 / cell_m.max(1e-6);
    let floor_f32: Vec<f32> = floor.iter().map(|&b| if b { 1.0 } else { 0.0 }).collect();
    let z_floor_src: Vec<f32> = (0..n).map(|i| if floor[i] { z[i] } else { 0.0 }).collect();
    let num = gaussian_filter_reflect(&z_floor_src, wb, hb, sig);
    let den = gaussian_filter_reflect(&floor_f32, wb, hb, sig);
    drop(floor_f32);
    drop(z_floor_src);
    let trend: Vec<f32> = (0..n)
        .map(|i| {
            if den[i] > 1e-3 {
                num[i] / den[i].max(1e-6)
            } else {
                z[i]
            }
        })
        .collect();
    drop(num);
    drop(den);

    let r_in_m = 150.0_f64;
    let r_prune_m = basin_min_width_m / 2.0;
    let mut pruned_px = 0usize;
    let two_pi = 2.0 * std::f64::consts::PI;
    let scale_ang = 16.0 / two_pi;
    let mut sec_angles = [0.0f64; 16];
    for (k, sa) in sec_angles.iter_mut().enumerate() {
        *sa = -std::f64::consts::PI + (k as f64 + 0.5) * (two_pi / 16.0);
    }
    let mut r_rings_used = Vec::new();

    for obj_id in 1..=n_comp {
        let n_px = comp_counts[obj_id];
        if n_px == 0 || small_mask[obj_id] {
            continue;
        }

        // 紧致切片补 1 像元 False 边框，确保边界对象内切全宽 EDT 精确
        let (br0, br1, bc0, bc1) = bbox[obj_id];
        let sh = br1 - br0;
        let sw = bc1 - bc0;
        let pw = sw + 2;
        let ph = sh + 2;
        let mut padded_obj = vec![false; pw * ph];
        for y in 0..sh {
            let s_off = (br0 + y) * wb + bc0;
            let d_off = (y + 1) * pw + 1;
            for x in 0..sw {
                if lbl[s_off + x] == obj_id as u32 {
                    padded_obj[d_off + x] = true;
                }
            }
        }
        let (edt, _) = edt_sampling(&padded_obj, pw, ph, py_m, px_m);
        let max_width_m = 2.0 * edt.into_iter().fold(0.0_f64, f64::max);
        if max_width_m < basin_min_width_m {
            stats.rejected.narrow += 1;
            continue;
        }

        // 自适应外环 [150 m, clip(1.5 * W, 600 m, 2500 m)]
        let r_ring_m = (1.5 * max_width_m).clamp(600.0, 2500.0);
        let pad_y = (r_ring_m / py_m.max(1e-6)).ceil() as usize + 1;
        let pad_x = (r_ring_m / px_m.max(1e-6)).ceil() as usize + 1;
        let r0 = br0.saturating_sub(pad_y);
        let r1 = (br1 + pad_y).min(hb);
        let c0 = bc0.saturating_sub(pad_x);
        let c1 = (bc1 + pad_x).min(wb);
        let lh = r1 - r0;
        let lw = c1 - c0;

        let mut obj = vec![false; lh * lw];
        let mut not_obj = vec![true; lh * lw];
        let mut obj_coords = Vec::with_capacity(n_px);
        let mut obj_z = Vec::with_capacity(n_px);
        let mut resid_obj = Vec::with_capacity(n_px);
        let mut sum_y = 0.0f64;
        let mut sum_x = 0.0f64;
        for y in 0..lh {
            let g_off = (r0 + y) * wb + c0;
            let l_off = y * lw;
            for x in 0..lw {
                if lbl[g_off + x] == obj_id as u32 {
                    obj[l_off + x] = true;
                    not_obj[l_off + x] = false;
                    obj_coords.push((y, x));
                    let zv = z[g_off + x];
                    obj_z.push(zv);
                    resid_obj.push(zv - trend[g_off + x]);
                    sum_y += y as f64;
                    sum_x += x as f64;
                }
            }
        }
        let (dist_out, _) = edt_sampling(&not_obj, lw, lh, py_m, px_m);
        let mut has_ring = false;
        for y in 0..lh {
            let g_off = (r0 + y) * wb + c0;
            let l_off = y * lw;
            for x in 0..lw {
                let d = dist_out[l_off + x];
                if d >= r_in_m && d <= r_ring_m && valid[g_off + x] {
                    has_ring = true;
                    break;
                }
            }
            if has_ring {
                break;
            }
        }
        if !has_ring {
            stats.rejected.low_rim += 1;
            continue;
        }

        // 内部去趋势起伏判别：P95 - P5 <= max_inner_relief_m
        let inner_relief =
            percentile_linear(&mut resid_obj, 95.0) - percentile_linear(&mut resid_obj, 5.0);
        if inner_relief > max_inner_relief_m {
            stats.rejected.inner_relief += 1;
            continue;
        }

        // 最小二乘拟合平面倾角判别：z = a + b*x + c*y（居中提高数值稳定性），倾角 <= 3.0°
        let cy_obj = sum_y / n_px as f64;
        let cx_obj = sum_x / n_px as f64;
        let mut ata = [[0.0f64; 3]; 3];
        let mut atz = [0.0f64; 3];
        for (idx, &(oy, ox)) in obj_coords.iter().enumerate() {
            let xm = (ox as f64 - cx_obj) * px_m;
            let ym = (oy as f64 - cy_obj) * py_m;
            let zv = obj_z[idx] as f64;
            let row = [1.0, xm, ym];
            for r in 0..3 {
                atz[r] += row[r] * zv;
                for c in 0..3 {
                    ata[r][c] += row[r] * row[c];
                }
            }
        }
        if let Some(coef) = solve_3x3(ata, atz) {
            let plane_deg = coef[1].hypot(coef[2]).atan().to_degrees();
            if plane_deg > 3.0 {
                stats.rejected.tilted += 1;
                continue;
            }
        }

        // 16 方位 P90 围限抬升判别（每个扇区至少 3 个环带像元才计为有效方位）
        let z_floor = median_f32(&mut obj_z);
        let mut sec_vals: [Vec<f32>; 16] = std::array::from_fn(|_| Vec::new());
        for y in 0..lh {
            let g_off = (r0 + y) * wb + c0;
            let l_off = y * lw;
            let dy_m = (y as f64 - cy_obj) * py_m;
            for x in 0..lw {
                let d = dist_out[l_off + x];
                if d >= r_in_m && d <= r_ring_m && valid[g_off + x] {
                    let dx_m = (x as f64 - cx_obj) * px_m;
                    let ang = dy_m.atan2(dx_m);
                    let sec = (((ang + std::f64::consts::PI) * scale_ang).floor() as i32) & 15;
                    sec_vals[sec as usize].push((z[g_off + x] as f64 - z_floor) as f32);
                }
            }
        }

        let mut valid_sec = [false; 16];
        let mut raised_sec = [false; 16];
        let mut n_valid_sec = 0usize;
        let mut n_raised_valid = 0usize;
        for k in 0..16 {
            if sec_vals[k].len() >= 3 {
                valid_sec[k] = true;
                n_valid_sec += 1;
                if percentile_linear(&mut sec_vals[k], 90.0) >= rim_rise_m {
                    raised_sec[k] = true;
                    n_raised_valid += 1;
                }
            }
        }
        if n_valid_sec == 0 {
            stats.rejected.low_rim += 1;
            continue;
        }
        let raised_frac = n_raised_valid as f64 / n_valid_sec as f64;

        // PCA 轴比与主轴方向角（与扇区角同一 (y, x) 约定）
        let (pca_ratio, major_ang) = if n_px >= 3 {
            let mut sxx = 0.0f64;
            let mut syy = 0.0f64;
            let mut sxy = 0.0f64;
            for &(oy, ox) in &obj_coords {
                let dy = (oy as f64 - cy_obj) * py_m;
                let dx = (ox as f64 - cx_obj) * px_m;
                syy += dy * dy;
                sxx += dx * dx;
                sxy += dy * dx;
            }
            let denom = (n_px - 1) as f64;
            let a = syy / denom;
            let b = sxy / denom;
            let d = sxx / denom;
            let tr = a + d;
            let disc = ((a - d) * (a - d) + 4.0 * b * b).sqrt();
            let l_min = (0.5 * (tr - disc)).max(1e-6);
            let l_max = (0.5 * (tr + disc)).max(l_min);
            let ratio = (l_max / l_min).sqrt();
            let (vy, vx) = if (l_max - d).abs() >= (l_max - a).abs() {
                (l_max - d, b)
            } else {
                (b, l_max - a)
            };
            let ang = if vy.abs() > 1e-18 || vx.abs() > 1e-18 {
                vy.atan2(vx)
            } else {
                0.0
            };
            (ratio, ang)
        } else {
            (1.0, 0.0)
        };

        // 垂直主轴两翼抬升率（|d| 在 (π/4, 3π/4) 区间）
        let mut left_tot = 0usize;
        let mut left_hi = 0usize;
        let mut right_tot = 0usize;
        let mut right_hi = 0usize;
        for k in 0..16 {
            if !valid_sec[k] {
                continue;
            }
            let d_ang = (sec_angles[k] - major_ang + std::f64::consts::PI).rem_euclid(two_pi)
                - std::f64::consts::PI;
            let ad = d_ang.abs();
            if ad > std::f64::consts::PI * 0.25 && ad < std::f64::consts::PI * 0.75 {
                if d_ang > 0.0 {
                    left_tot += 1;
                    if raised_sec[k] {
                        left_hi += 1;
                    }
                } else {
                    right_tot += 1;
                    if raised_sec[k] {
                        right_hi += 1;
                    }
                }
            }
        }
        let left_frac = if left_tot > 0 {
            left_hi as f64 / left_tot as f64
        } else {
            0.0
        };
        let right_frac = if right_tot > 0 {
            right_hi as f64 / right_tot as f64
        } else {
            0.0
        };

        // 强判据正交分离 山间盆地(1) vs 宽谷盆地(2)，严禁兜底归入宽谷
        let bcode = if n_valid_sec >= MIN_IB_VALID_SECTORS && raised_frac >= 0.75 && pca_ratio <= 3.0
        {
            1u8
        } else if max_width_m >= wide_valley_min_width_m
            && left_frac >= 0.50
            && right_frac >= 0.50
            && raised_frac >= 0.40
        {
            2u8
        } else {
            stats.rejected.not_enclosed += 1;
            continue;
        };

        // 窄臂剪除：按 basin_min_width_m / 2 执行欧氏距离变换开运算，残片 < basin_min_ha 丢弃
        let lpw = lw + 2;
        let lph = lh + 2;
        let mut pad_lobj = vec![false; lpw * lph];
        for y in 0..lh {
            let s_off = y * lw;
            let d_off = (y + 1) * lpw + 1;
            pad_lobj[d_off..(d_off + lw)].copy_from_slice(&obj[s_off..(s_off + lw)]);
        }
        let (edt_in_pad, _) = edt_sampling(&pad_lobj, lpw, lph, py_m, px_m);
        let mut not_eroded = vec![true; lh * lw];
        let mut any_eroded = false;
        for y in 0..lh {
            let p_off = (y + 1) * lpw + 1;
            let l_off = y * lw;
            for x in 0..lw {
                if edt_in_pad[p_off + x] >= r_prune_m {
                    not_eroded[l_off + x] = false;
                    any_eroded = true;
                }
            }
        }
        let mut pruned = vec![false; lh * lw];
        let mut any_pruned = false;
        if any_eroded {
            let (d_to_eroded, _) = edt_sampling(&not_eroded, lw, lh, py_m, px_m);
            for i in 0..(lh * lw) {
                if obj[i] && d_to_eroded[i] <= r_prune_m {
                    pruned[i] = true;
                    any_pruned = true;
                }
            }
        }

        let mut keep = vec![false; lh * lw];
        let mut keep_cnt = 0usize;
        if any_pruned {
            let (plbl, pn) = label_4(&pruned, lw, lh);
            if pn > 0 {
                let mut pcnt = vec![0usize; pn + 1];
                for &id in &plbl {
                    if id > 0 {
                        pcnt[id as usize] += 1;
                    }
                }
                for i in 0..(lh * lw) {
                    let id = plbl[i] as usize;
                    if id > 0 && pcnt[id] >= min_px && (pcnt[id] as f64 * px_area_ha) >= basin_min_ha
                    {
                        keep[i] = true;
                        keep_cnt += 1;
                    }
                }
            }
        }

        if keep_cnt == 0 {
            stats.rejected.narrow += 1;
            continue;
        }

        for y in 0..lh {
            let g_off = (r0 + y) * wb + c0;
            let l_off = y * lw;
            for x in 0..lw {
                if keep[l_off + x] {
                    basin[g_off + x] = bcode;
                }
            }
        }
        if bcode == 1 {
            stats.ib += 1;
        } else {
            stats.wv += 1;
        }
        stats.total += 1;
        r_rings_used.push(r_ring_m);
        pruned_px += n_px - keep_cnt;
    }

    stats.pruned_ha = ((pruned_px as f64 * px_area_ha) * 100.0).round() / 100.0;
    if !r_rings_used.is_empty() {
        let mean_r = r_rings_used.iter().sum::<f64>() / r_rings_used.len() as f64;
        stats.mean_r_ring_m = Some((mean_r * 10.0).round() / 10.0);
    }
    (basin, stats)
}

// =============================================================================
// 主网格引擎：compute_proto_b_v2_grid
// =============================================================================

#[allow(clippy::too_many_arguments)]
pub fn compute_proto_b_v2_grid(
    z_m: &[f32],
    valid: &[bool],
    rows: usize,
    cols: usize,
    px: f64,
    py: f64,
    params: &ProtoBParams,
    compact_work_fields: bool,
    progress_cb: &dyn Fn(f32, &str) -> bool,
) -> Result<ProtoBGridResult> {
    params.validate()?;
    let t0 = Instant::now();
    let n = rows * cols;
    let dem_res = (px * py).sqrt();
    let hill_elev = params.hill_elev_max_m as f32;
    let hill_rel = params.hill_relief_max_m as f32;

    if rows == 0 || cols == 0 || !valid.iter().any(|&b| b) {
        return Ok(ProtoBGridResult {
            class_grid: vec![0u8; n],
            slope_smooth: vec![f32::NAN; n],
            h_rel: vec![f32::NAN; n],
            rel_macro: vec![f32::NAN; n],
            z_macro: vec![f32::NAN; n],
            tpi300: vec![f32::NAN; n],
            tpi1800: vec![f32::NAN; n],
            cls_w: vec![0u8; n],
            work_width: cols,
            work_height: rows,
            work_res_m: dem_res,
            coarse_res_m: 60.0_f64.max(dem_res),
            work_factor: 1,
            fields_at_work_res: false,
            all_src_valid: false,
            basin_stats: BasinStats {
                adaptive_r_ring_range_m: [600.0, 2500.0],
                ..Default::default()
            },
            timings: StageTimings::default(),
        });
    }

    let check_ok = |pct: f32, msg: &str| -> Result<()> {
        if !progress_cb(pct, msg) {
            return Err(CoreError::Cancelled);
        }
        Ok(())
    };

    let all_src_valid = valid.iter().all(|&b| b);
    let coarse_factor = compute_coarse_factor(px, py, rows, cols);
    let coarse_px = px * coarse_factor as f64;
    let coarse_py = py * coarse_factor as f64;
    let coarse_res = (coarse_px * coarse_py).sqrt();

    let work_factor = if dem_res < 25.0 && n > 4_000_000 {
        let mut wf = round_even_usize(30.0 / dem_res.max(1e-6)).max(1);
        if coarse_factor >= wf && !coarse_factor.is_multiple_of(wf) {
            let ratio = round_even_usize(coarse_factor as f64 / wf as f64).max(1);
            wf = (coarse_factor / ratio).max(1);
        }
        wf
    } else {
        1
    };
    let work_px = px * work_factor as f64;
    let work_py = py * work_factor as f64;
    let work_res = (work_px * work_py).sqrt();
    let c_to_w = coarse_factor
        .is_multiple_of(work_factor)
        .then_some((coarse_factor / work_factor).max(1));

    let (z_w, valid_w, ww, hw) = if work_factor > 1 {
        let (zw_raw, mut vw, cw, ch) = downsample_block_mean_valid(z_m, valid, cols, rows, work_factor);
        let zw_fin: Vec<bool> = zw_raw.iter().map(|v| v.is_finite()).collect();
        let zw_fill = fill_nodata_nearest(&zw_raw, &zw_fin, cw, ch);
        if !vw.iter().any(|&b| b) {
            vw.fill(true);
        }
        (zw_fill, vw, cw, ch)
    } else {
        let zf = fill_nodata_nearest(z_m, valid, cols, rows);
        (zf, valid.to_vec(), cols, rows)
    };
    let nw = ww * hw;

    check_ok(15.0, "Level-1A：计算抗噪宏观高程与 1 km 起伏场 ...")?;
    let t_l1 = Instant::now();
    let (z_c, mut valid_c, wc, hc) = if work_factor > 1 {
        if let Some(cw_ratio) = c_to_w {
            let (zc, wc2, hc2) = downsample_block_mean_f32(&z_w, ww, hw, cw_ratio);
            let vc = downsample_block_mean_bool(&valid_w, ww, hw, cw_ratio);
            (zc, vc, wc2, hc2)
        } else {
            let (zc_raw, vc, wc2, hc2) =
                downsample_block_mean_valid(z_m, valid, cols, rows, coarse_factor);
            let zc_fin: Vec<bool> = zc_raw.iter().map(|v| v.is_finite()).collect();
            let zc = fill_nodata_nearest(&zc_raw, &zc_fin, wc2, hc2);
            (zc, vc, wc2, hc2)
        }
    } else {
        let (zc, wc2, hc2) = downsample_block_mean_f32(&z_w, ww, hw, coarse_factor);
        let vc = if all_src_valid {
            vec![true; wc2 * hc2]
        } else {
            downsample_block_mean_bool(valid, cols, rows, coarse_factor)
        };
        (zc, vc, wc2, hc2)
    };
    if !valid_c.iter().any(|&b| b) {
        valid_c.fill(true);
    }
    let nc = wc * hc;

    let k_asf = round_even_usize(300.0 / coarse_res.max(1.0)).max(1);
    let sigma_macro = (1.5 * (60.0 / coarse_res.max(1.0))).clamp(0.5, 2.5);
    let r1k = round_even_usize(1000.0 / coarse_res.max(1.0)).max(1);
    let win1k = 2 * r1k + 1;
    let r1800 = round_even_usize(1800.0 / coarse_res.max(1.0)).max(1);
    let win1800 = 2 * r1800 + 1;
    let use_asf = k_asf >= 2 && hc.min(wc) >= k_asf;

    let (z_macro_c, tpi1800_c, rel_macro_c) = rayon::join(
        || {
            let zmac = gaussian_filter_reflect(&z_c, wc, hc, sigma_macro);
            let u18 = uniform_filter_nearest_2d(&z_c, wc, hc, win1800, win1800);
            let t18: Vec<f32> = z_c.iter().zip(u18.iter()).map(|(a, b)| a - b).collect();
            (zmac, t18)
        },
        || {
            let z_asf = if use_asf {
                let (op, cl) = rayon::join(
                    || grey_opening_2d(&z_c, wc, hc, k_asf),
                    || grey_closing_2d(&z_c, wc, hc, k_asf),
                );
                op.iter()
                    .zip(cl.iter())
                    .map(|(a, b)| 0.5f32 * (a + b))
                    .collect()
            } else {
                z_c.clone()
            };
            let (rmax, rmin) = rayon::join(
                || minmax_filter_2d(&z_asf, wc, hc, win1k, win1k, true, BoundaryMode::Nearest),
                || minmax_filter_2d(&z_asf, wc, hc, win1k, win1k, false, BoundaryMode::Nearest),
            );
            let raw_rel: Vec<f32> = rmax.iter().zip(rmin.iter()).map(|(a, b)| a - b).collect();
            gaussian_filter_reflect(&raw_rel, wc, hc, 1.0)
        },
    )
    .pipe(|((zmac, t18), rel)| (zmac, t18, rel));

    let basin_eligible_c: Vec<bool> = (0..nc)
        .map(|i| {
            let is_hill = z_macro_c[i] < hill_elev && rel_macro_c[i] <= hill_rel;
            !is_hill && z_macro_c[i] >= hill_elev
        })
        .collect();
    let t_l1_s = t_l1.elapsed().as_secs_f64();

    check_ok(35.0, "Level-2：计算多尺度谷脊包络与连续相对坡位场 ...")?;
    let t_l2 = Instant::now();
    let k300x = round_even_usize(300.0 / work_px.max(1e-6)).max(1);
    let k300y = round_even_usize(300.0 / work_py.max(1e-6)).max(1);

    let run_env = |kind_max: bool, rad_m: f64| -> Vec<f32> {
        let kx = round_even_usize(rad_m / work_px.max(1e-6)).max(1);
        let ky = round_even_usize(rad_m / work_py.max(1e-6)).max(1);
        let sig = (0.22 * ((kx * ky) as f64).sqrt()).clamp(0.6, 3.0);
        let raw = minmax_filter_2d(
            &z_w,
            ww,
            hw,
            2 * ky + 1,
            2 * kx + 1,
            kind_max,
            BoundaryMode::Nearest,
        );
        gaussian_filter_reflect(&raw, ww, hw, sig)
    };

    let (z_w_smooth, tpi300_w) = rayon::join(
        || gaussian_filter_reflect(&z_w, ww, hw, 0.8),
        || {
            let u300 = uniform_filter_nearest_2d(&z_w, ww, hw, 2 * k300y + 1, 2 * k300x + 1);
            z_w.iter().zip(u300.iter()).map(|(a, b)| a - b).collect::<Vec<f32>>()
        },
    );
    let rel_macro_w = resize_bilinear(&rel_macro_c, wc, hc, ww, hw, c_to_w);
    let z_macro_w = resize_bilinear(&z_macro_c, wc, hc, ww, hw, c_to_w);
    let tpi1800_w = resize_bilinear(&tpi1800_c, wc, hc, ww, hw, c_to_w);
    drop(rel_macro_c);
    drop(z_macro_c);

    let slope_w = slope_deg_anisotropic(&z_w_smooth, ww, hw, work_py, work_px);
    drop(z_w_smooth);

    // 逐尺度计算并立即融合释放包络数组，控制峰值内存
    let scale_defs: [(f64, f32, f32); 3] = [
        (180.0, 0.45, 0.15),
        (480.0, 0.40, 0.45),
        (960.0, 0.15, 0.40),
    ];
    let mut h_rel_w = vec![0f32; nw];
    for &(rad_m, c_hill, c_mtn) in &scale_defs {
        let (z_min, z_max) = rayon::join(|| run_env(false, rad_m), || run_env(true, rad_m));
        h_rel_w
            .par_iter_mut()
            .enumerate()
            .for_each(|(i, out)| {
                let w_mtn = ((rel_macro_w[i] - 120.0f32) * (1.0f32 / 240.0f32)).clamp(0.0, 1.0);
                let span = (z_max[i] - z_min[i]).max(5.0);
                let hs = ((z_w[i] - z_min[i]) / span).clamp(0.0, 1.0);
                let ws = c_hill + (c_mtn - c_hill) * w_mtn;
                *out += hs * ws;
            });
    }
    for v in &mut h_rel_w {
        *v = v.clamp(0.0, 1.0);
    }

    let is_hill_w: Vec<bool> = (0..nw)
        .map(|i| z_macro_w[i] < hill_elev && rel_macro_w[i] <= hill_rel)
        .collect();
    let basin_eligible_w: Vec<bool> = (0..nw)
        .map(|i| !is_hill_w[i] && z_macro_w[i] >= hill_elev)
        .collect();
    let t_l2_s = t_l2.elapsed().as_secs_f64();

    check_ok(55.0, "Level-1B：提取山地对象级山间盆地与宽谷盆地 ...")?;
    let t_basin = Instant::now();
    drop(z_c);
    drop(tpi1800_c);
    drop(basin_eligible_c);
    drop(valid_c);

    let target_b = round_even_usize(30.0 / work_res.max(1e-6)).max(1);
    let cw = (coarse_factor / work_factor).max(1);
    let b = (1..=cw)
        .filter(|&d| cw.is_multiple_of(d) && d <= target_b)
        .max()
        .unwrap_or(1);
    let (zb, h_rel_b, tpi1800_b, valid_b, elig_b, wb_b, hb_b) = if b == 1 {
        (
            z_w,
            h_rel_w.clone(),
            tpi1800_w.clone(),
            valid_w.clone(),
            basin_eligible_w.clone(),
            ww,
            hw,
        )
    } else {
        let (zb2, wb2, hb2) = downsample_block_mean_f32(&z_w, ww, hw, b);
        drop(z_w);
        let (hr2, _, _) = downsample_block_mean_f32(&h_rel_w, ww, hw, b);
        let (t18_2, _, _) = downsample_block_mean_f32(&tpi1800_w, ww, hw, b);
        let vb2 = downsample_block_mean_bool(&valid_w, ww, hw, b);
        let eb2 = downsample_block_mean_bool(&basin_eligible_w, ww, hw, b);
        (zb2, hr2, t18_2, vb2, eb2, wb2, hb2)
    };
    let b_px = work_px * b as f64;
    let b_py = work_py * b as f64;
    let zb_smooth = gaussian_filter_reflect(&zb, wb_b, hb_b, 0.5);
    let slope_floor = slope_deg_anisotropic(&zb_smooth, wb_b, hb_b, b_py, b_px);
    drop(zb_smooth);

    let (basin_b, basin_stats) = extract_mountain_basins(
        &zb,
        &slope_floor,
        &h_rel_b,
        &tpi1800_b,
        &elig_b,
        &valid_b,
        wb_b,
        hb_b,
        b_px,
        b_py,
        params.basin_min_ha,
        params.basin_min_width_m,
        params.basin_floor_slope_deg,
        params.basin_rim_rise_m,
        params.basin_max_inner_relief_m,
        params.wide_valley_min_width_m,
    );
    drop(zb);
    drop(slope_floor);
    drop(h_rel_b);
    drop(tpi1800_b);
    drop(elig_b);
    drop(valid_b);

    // HC-05 高凸缓坡山顶台地显式护栏
    let hc05_w: Vec<bool> = (0..nw)
        .map(|i| {
            valid_w[i]
                && h_rel_w[i] > 0.65
                && slope_w[i] < 6.0
                && (tpi1800_w[i] > 10.0 || tpi300_w[i] > 10.0)
        })
        .collect();

    let mut basin_w = if b > 1 {
        resize_nearest_u8(&basin_b, wb_b, hb_b, ww, hw, Some(b))
    } else {
        basin_b
    };
    for i in 0..nw {
        if !basin_eligible_w[i] || hc05_w[i] || h_rel_w[i] > 0.55 || tpi300_w[i] > 10.0 {
            basin_w[i] = 0;
        }
    }

    if basin_w.iter().any(|&v| v > 0) {
        let floor_slope_f32 = params.basin_floor_slope_deg as f32;
        let b1: Vec<bool> = basin_w.iter().map(|&v| v == 1).collect();
        let b2: Vec<bool> = basin_w.iter().map(|&v| v == 2).collect();
        let d1 = if b1.iter().any(|&b| b) {
            dilate8_bool(&b1, ww, hw)
        } else {
            vec![false; nw]
        };
        let d2 = if b2.iter().any(|&b| b) {
            dilate8_bool(&b2, ww, hw)
        } else {
            vec![false; nw]
        };
        for i in 0..nw {
            let bmask = b1[i] || b2[i];
            let near_b = (d1[i] || d2[i]) && !bmask;
            if near_b
                && basin_eligible_w[i]
                && valid_w[i]
                && !hc05_w[i]
                && slope_w[i] <= floor_slope_f32
                && h_rel_w[i] <= 0.38
                && tpi1800_w[i] <= 8.0
                && tpi300_w[i] <= 10.0
            {
                if d2[i] && !d1[i] {
                    basin_w[i] = 2;
                }
                if d1[i] {
                    basin_w[i] = 1;
                }
            }
        }
        let min_basin_px =
            round_even_usize(SMALL_PATCH_HA.max(0.5 * params.basin_min_ha) * 10_000.0 / (work_px * work_py))
                .max(1);
        for bcode in [1u8, 2u8] {
            let mut r0 = hw;
            let mut r1 = 0usize;
            let mut c0 = ww;
            let mut c1 = 0usize;
            let mut any = false;
            for y in 0..hw {
                let off = y * ww;
                for x in 0..ww {
                    if basin_w[off + x] == bcode {
                        any = true;
                        r0 = r0.min(y);
                        r1 = r1.max(y + 1);
                        c0 = c0.min(x);
                        c1 = c1.max(x + 1);
                    }
                }
            }
            if !any {
                continue;
            }
            let sw = c1 - c0;
            let sh = r1 - r0;
            let mut sub_bm = vec![false; sw * sh];
            for y in 0..sh {
                for x in 0..sw {
                    if basin_w[(r0 + y) * ww + (c0 + x)] == bcode {
                        sub_bm[y * sw + x] = true;
                    }
                }
            }
            let (blbl, bn) = label_4(&sub_bm, sw, sh);
            if bn > 0 {
                let mut cnts = vec![0usize; bn + 1];
                for &id in &blbl {
                    cnts[id as usize] += 1;
                }
                for y in 0..sh {
                    for x in 0..sw {
                        let id = blbl[y * sw + x] as usize;
                        if id > 0 && cnts[id] < min_basin_px {
                            basin_w[(r0 + y) * ww + (c0 + x)] = 0;
                        }
                    }
                }
            }
        }
    }
    for i in 0..nw {
        if !basin_eligible_w[i] || hc05_w[i] {
            basin_w[i] = 0;
        }
    }
    let t_basin_s = t_basin.elapsed().as_secs_f64();

    check_ok(75.0, "Level-2B：8 类拼装与零跨界空间正则化 ...")?;
    let t_asm = Instant::now();
    let mut cls_w = vec![0u8; nw];
    let mut hill_valid = vec![false; nw];
    let mut mtn_slope = vec![false; nw];
    let third = 1.0f32 / 3.0f32;
    let two_third = 2.0f32 / 3.0f32;

    for i in 0..nw {
        if !valid_w[i] {
            continue;
        }
        if is_hill_w[i] {
            hill_valid[i] = true;
            let hr = h_rel_w[i];
            let mut c = if hr < third {
                3u8
            } else if hr < two_third {
                4u8
            } else {
                5u8
            };
            if !hc05_w[i] && slope_w[i] <= 6.5 && hr <= 0.42 && tpi1800_w[i] <= 8.0 {
                c = 3;
            }
            cls_w[i] = c;
        } else if basin_w[i] > 0 {
            cls_w[i] = basin_w[i];
        } else {
            mtn_slope[i] = true;
            let hr = h_rel_w[i];
            cls_w[i] = if hr < third {
                6u8
            } else if hr < two_third {
                7u8
            } else {
                8u8
            };
        }
    }
    drop(basin_w);
    drop(basin_eligible_w);

    let min_patch_px = round_even_usize(SMALL_PATCH_HA * 10_000.0 / (work_px * work_py)).max(1);
    let maj_size = if hw.min(ww) >= 7 { 5 } else { 3 };
    if hill_valid.iter().any(|&b| b) {
        majority_smooth_in_domain(&mut cls_w, &hill_valid, &[3, 4, 5], ww, hw, maj_size);
        absorb_small_patches_in_domain(&mut cls_w, &hill_valid, &[3, 4, 5], ww, hw, min_patch_px);
    }
    if mtn_slope.iter().any(|&b| b) {
        majority_smooth_in_domain(&mut cls_w, &mtn_slope, &[6, 7, 8], ww, hw, maj_size);
        absorb_small_patches_in_domain(&mut cls_w, &mtn_slope, &[6, 7, 8], ww, hw, min_patch_px);
    }

    // HC-05 终态硬护栏
    let mut hc05_bad = vec![false; nw];
    let mut any_bad = false;
    for i in 0..nw {
        if hc05_w[i] && matches!(cls_w[i], 1 | 2 | 3 | 6) {
            hc05_bad[i] = true;
            any_bad = true;
        }
    }
    if any_bad {
        let low_mask: Vec<bool> = cls_w.iter().map(|&c| c == 3 || c == 6).collect();
        let low_adj = dilate8_bool(&low_mask, ww, hw);
        for i in 0..nw {
            if hc05_bad[i] {
                if is_hill_w[i] {
                    cls_w[i] = if low_adj[i] { 4 } else { 5 };
                } else {
                    cls_w[i] = if low_adj[i] { 7 } else { 8 };
                }
            }
        }
    }
    for i in 0..nw {
        if !valid_w[i] {
            cls_w[i] = 0;
        }
    }
    drop(hc05_w);
    drop(hill_valid);
    drop(mtn_slope);
    drop(is_hill_w);

    let (class_grid, h_rel, rel_macro, z_macro, tpi300, tpi1800, slope_smooth, fields_at_work_res) =
        if work_factor > 1 {
            let mut cg = resize_nearest_u8(&cls_w, ww, hw, cols, rows, Some(work_factor));
            if !all_src_valid {
                for y in 0..rows {
                    let off = y * cols;
                    for x in 0..cols {
                        let i = off + x;
                        if !valid[i] {
                            cg[i] = 0;
                        } else if cg[i] == 0 {
                            let hr = sample_bilinear_at_point(&h_rel_w, ww, hw, y, x, work_factor);
                            let rm = sample_bilinear_at_point(&rel_macro_w, ww, hw, y, x, work_factor);
                            let zm = sample_bilinear_at_point(&z_macro_w, ww, hw, y, x, work_factor);
                            let t18 = sample_bilinear_at_point(&tpi1800_w, ww, hw, y, x, work_factor);
                            let t3 = sample_bilinear_at_point(&tpi300_w, ww, hw, y, x, work_factor);
                            let sl = sample_bilinear_at_point(&slope_w, ww, hw, y, x, work_factor);
                            let is_hc05 = hr > 0.65 && sl < 6.0 && (t18 > 10.0 || t3 > 10.0);
                            let is_hill = zm < hill_elev && rm <= hill_rel;
                            cg[i] = if is_hill {
                                if is_hc05 {
                                    5
                                } else if (sl <= 6.5 && hr <= 0.42 && t18 <= 8.0) || hr < third {
                                    3
                                } else if hr < two_third {
                                    4
                                } else {
                                    5
                                }
                            } else if is_hc05 {
                                8
                            } else if hr < third {
                                6
                            } else if hr < two_third {
                                7
                            } else {
                                8
                            };
                        }
                    }
                }
            }
            if compact_work_fields {
                (cg, h_rel_w, rel_macro_w, z_macro_w, tpi300_w, tpi1800_w, slope_w, true)
            } else {
                let hr = resize_bilinear(&h_rel_w, ww, hw, cols, rows, Some(work_factor));
                let rm = resize_bilinear(&rel_macro_w, ww, hw, cols, rows, Some(work_factor));
                let zm = resize_bilinear(&z_macro_w, ww, hw, cols, rows, Some(work_factor));
                let t3 = resize_bilinear(&tpi300_w, ww, hw, cols, rows, Some(work_factor));
                let t18 = resize_bilinear(&tpi1800_w, ww, hw, cols, rows, Some(work_factor));
                let sl = resize_bilinear(&slope_w, ww, hw, cols, rows, Some(work_factor));
                (cg, hr, rm, zm, t3, t18, sl, false)
            }
        } else {
            let mut cg = cls_w.clone();
            if !all_src_valid {
                for i in 0..n {
                    if !valid[i] {
                        cg[i] = 0;
                    }
                }
            }
            (cg, h_rel_w, rel_macro_w, z_macro_w, tpi300_w, tpi1800_w, slope_w, false)
        };

    // 硬不变式校验：分类有效像元数 == 源有效像元数
    let n_cls_valid = class_grid.par_iter().filter(|&&c| c != 0).count();
    let n_src_valid = if all_src_valid {
        n
    } else {
        valid.par_iter().filter(|&&b| b).count()
    };
    if n_cls_valid != n_src_valid {
        return Err(CoreError::Invalid(format!(
            "分类有效像元数 ({n_cls_valid}) 与源有效像元数 ({n_src_valid}) 不一致"
        )));
    }

    let t_asm_s = t_asm.elapsed().as_secs_f64();
    let total_s = t0.elapsed().as_secs_f64();
    Ok(ProtoBGridResult {
        class_grid,
        slope_smooth,
        h_rel,
        rel_macro,
        z_macro,
        tpi300,
        tpi1800,
        cls_w,
        work_width: ww,
        work_height: hw,
        work_res_m: (work_res * 100.0).round() / 100.0,
        coarse_res_m: (coarse_res * 100.0).round() / 100.0,
        work_factor,
        fields_at_work_res,
        all_src_valid,
        basin_stats,
        timings: StageTimings {
            level1_macro_s: (t_l1_s * 10_000.0).round() / 10_000.0,
            level2_hrel_s: (t_l2_s * 10_000.0).round() / 10_000.0,
            level1_basin_s: (t_basin_s * 10_000.0).round() / 10_000.0,
            assemble_reg_s: (t_asm_s * 10_000.0).round() / 10_000.0,
            grid_total_s: (total_s * 10_000.0).round() / 10_000.0,
        },
    })
}

trait PipeExt: Sized {
    fn pipe<R>(self, f: impl FnOnce(Self) -> R) -> R {
        f(self)
    }
}
impl<T> PipeExt for T {}

// =============================================================================
// 派生产品：地貌亚类、像元置信度、全域统计报告
// =============================================================================

/// 地貌亚类（1低丘/2高丘/3低山/4中山/5高山/6极高山/7盆地，0=NoData）。
#[allow(clippy::too_many_arguments)]
pub fn compute_geomorph_subclass(
    z_m: &[f32],
    valid: &[bool],
    class_grid: &[u8],
    rel_macro: &[f32],
    rows: usize,
    cols: usize,
    work_width: usize,
    work_height: usize,
    work_factor: usize,
    fields_at_work_res: bool,
    hill_elev_max_m: f32,
) -> Vec<u8> {
    let n = rows * cols;
    let mut sub = vec![0u8; n];
    sub.par_chunks_mut(cols).enumerate().for_each(|(y, row)| {
        let off = y * cols;
        for (x, cell) in row.iter_mut().enumerate() {
            let i = off + x;
            if !valid[i] || class_grid[i] == 0 {
                continue;
            }
            let c = class_grid[i];
            if c == 1 || c == 2 {
                *cell = 7;
            } else if c == 3 || c == 4 || c == 5 {
                let rm = if fields_at_work_res {
                    let wy = (y / work_factor.max(1)).min(work_height - 1);
                    let wx = (x / work_factor.max(1)).min(work_width - 1);
                    rel_macro[wy * work_width + wx]
                } else {
                    rel_macro[i]
                };
                *cell = if rm >= 200.0 { 2 } else { 1 };
            } else {
                let z = z_m[i];
                *cell = if z < hill_elev_max_m || z < 1000.0 {
                    3
                } else if z < 3500.0 {
                    4
                } else if z < 5000.0 {
                    5
                } else {
                    6
                };
            }
        }
    });
    sub
}

/// 连续场像元置信度（0..1，NoData 为 NaN；距三分界线裕度 + 盆地低坡裕度）。
pub fn compute_pixel_confidence(grid: &ProtoBGridResult, valid: &[bool], rows: usize, cols: usize) -> Vec<f32> {
    let n = rows * cols;
    let mut conf = vec![f32::NAN; n];
    let wf = grid.work_factor.max(1);
    conf.par_chunks_mut(cols).enumerate().for_each(|(y, row)| {
        let off = y * cols;
        for (x, cell) in row.iter_mut().enumerate() {
            let i = off + x;
            if !valid[i] || grid.class_grid[i] == 0 {
                continue;
            }
            let fi = if grid.fields_at_work_res {
                let wy = (y / wf).min(grid.work_height - 1);
                let wx = (x / wf).min(grid.work_width - 1);
                wy * grid.work_width + wx
            } else {
                i
            };
            let c = grid.class_grid[i];
            if c == 1 || c == 2 {
                let sl = grid.slope_smooth[fi].max(0.0);
                *cell = (0.95 - (sl - 3.0).max(0.0) / 18.0 * 0.45).clamp(0.45, 0.99);
            } else {
                let hr = grid.h_rel[fi];
                let d1 = (hr - 1.0 / 3.0).abs();
                let d2 = (hr - 2.0 / 3.0).abs();
                let margin = d1.min(d2).min(1.0 / 3.0) * 3.0;
                *cell = (0.45 + 0.50 * margin).clamp(0.45, 0.95);
            }
        }
    });
    conf
}

/// 统计 8 类栅格像元数、面积(km²)、占比与 4-邻域连通斑块指标。
pub fn compute_raster_report(
    grid: &ProtoBGridResult,
    rows: usize,
    cols: usize,
    px: f64,
    py: f64,
    crs_str: &str,
    params: &ProtoBParams,
) -> ProtoBRasterReport {
    let px_km2 = (px * py) / 1_000_000.0;
    let px_ha = (px * py) / 10_000.0;

    let mut class_px = [0usize; 9];
    for &c in &grid.class_grid {
        if c <= 8 {
            class_px[c as usize] += 1;
        }
    }
    let total_valid_px: usize = class_px[1..9].iter().sum();
    let total_valid_km2 = (total_valid_px as f64 * px_km2 * 10_000.0).round() / 10_000.0;

    let use_work_iso = grid.work_factor > 1
        && grid.all_src_valid
        && grid.work_height * grid.work_factor >= rows
        && grid.work_width * grid.work_factor >= cols;

    let (eff_hw, eff_ww, area_w): (usize, usize, Vec<u64>) = if use_work_iso {
        let wf = grid.work_factor;
        let mut my = vec![wf as u64; grid.work_height];
        let rem_y = rows % wf;
        if rem_y != 0 && (rows / wf) < grid.work_height {
            my[rows / wf] = rem_y as u64;
            for v in &mut my[(rows / wf + 1)..] {
                *v = 0;
            }
        }
        let mut mx = vec![wf as u64; grid.work_width];
        let rem_x = cols % wf;
        if rem_x != 0 && (cols / wf) < grid.work_width {
            mx[cols / wf] = rem_x as u64;
            for v in &mut mx[(cols / wf + 1)..] {
                *v = 0;
            }
        }
        let eh = my.iter().filter(|&&v| v > 0).count();
        let ew = mx.iter().filter(|&&v| v > 0).count();
        let mut wts = vec![0u64; eh * ew];
        for y in 0..eh {
            for x in 0..ew {
                wts[y * ew + x] = my[y] * mx[x];
            }
        }
        (eh, ew, wts)
    } else {
        (0, 0, Vec::new())
    };

    let mut by_class = Vec::with_capacity(8);
    let mut total_patches = 0usize;
    for code in 1u8..=8 {
        let n_px = class_px[code as usize];
        let area_km2 = (n_px as f64 * px_km2 * 10_000.0).round() / 10_000.0;
        let pct = if total_valid_px > 0 {
            ((100.0 * n_px as f64 / total_valid_px as f64) * 1000.0).round() / 1000.0
        } else {
            0.0
        };
        let (patches, med_ha) = if n_px > 0 {
            if use_work_iso {
                let mut m = vec![false; eff_hw * eff_ww];
                for y in 0..eff_hw {
                    for x in 0..eff_ww {
                        if grid.cls_w[y * grid.work_width + x] == code {
                            m[y * eff_ww + x] = true;
                        }
                    }
                }
                let (lbl, nc) = label_4(&m, eff_ww, eff_hw);
                let mut cnts = vec![0f32; nc];
                for (i, &id) in lbl.iter().enumerate() {
                    if id > 0 {
                        cnts[id as usize - 1] += area_w[i] as f32;
                    }
                }
                let med = if cnts.is_empty() {
                    0.0
                } else {
                    ((median_f32(&mut cnts) * px_ha) * 1000.0).round() / 1000.0
                };
                (nc, med)
            } else {
                let m: Vec<bool> = grid.class_grid.iter().map(|&c| c == code).collect();
                let (lbl, nc) = label_4(&m, cols, rows);
                let mut cnts = vec![0f32; nc];
                for &id in &lbl {
                    if id > 0 {
                        cnts[id as usize - 1] += 1.0;
                    }
                }
                let med = if cnts.is_empty() {
                    0.0
                } else {
                    ((median_f32(&mut cnts) * px_ha) * 1000.0).round() / 1000.0
                };
                (nc, med)
            }
        } else {
            (0, 0.0)
        };
        total_patches += patches;
        by_class.push(ClassReportRow {
            code,
            name: class_name(code).to_string(),
            membership_f: MEMBERSHIP_F[code as usize],
            color: HEX_COLORS[code as usize].to_string(),
            pixels: n_px,
            area_km2,
            pct,
            patches,
            median_patch_ha: med_ha,
        });
    }

    ProtoBRasterReport {
        algorithm: "Proto-B v2.1 (西南区 500 m 官方口径 + 盆地强判据 + 窄臂剪除 + 最小期望风险)"
            .to_string(),
        crs: crs_str.to_string(),
        width: cols,
        height: rows,
        cell_size_x_m: (px * 10_000.0).round() / 10_000.0,
        cell_size_y_m: (py * 10_000.0).round() / 10_000.0,
        total_valid_px,
        total_valid_km2,
        total_patches,
        basin_objects: grid.basin_stats.clone(),
        by_class,
        timings_s: grid.timings.clone(),
        params: ReportParams {
            topo_mode: "full_region".to_string(),
            hill_elev_max_m: params.hill_elev_max_m,
            hill_relief_max_m: params.hill_relief_max_m,
            basin_min_ha: params.basin_min_ha,
            basin_min_width_m: params.basin_min_width_m,
            basin_slope_guard_deg: params.basin_slope_guard_deg,
            basin_floor_slope_deg: params.basin_floor_slope_deg,
            basin_rim_rise_m: params.basin_rim_rise_m,
            basin_max_inner_relief_m: params.basin_max_inner_relief_m,
            wide_valley_min_width_m: params.wide_valley_min_width_m,
        },
    }
}

pub fn format_text_report(rep: &ProtoBRasterReport) -> String {
    let mut s = String::new();
    s.push_str("TerraPos v0.2.0 — Proto-B v2.1 地形部位划分报告\n");
    s.push_str("================================================\n");
    s.push_str(&format!(
        "算法: {}\n坐标系: {} | 网格: {}x{} @ {:.2} x {:.2} m\n",
        rep.algorithm, rep.crs, rep.width, rep.height, rep.cell_size_x_m, rep.cell_size_y_m
    ));
    s.push_str(&format!(
        "参数: 丘山界={:.0}m | 深谷起伏={:.0}m | 盆地>={:.1}ha/{:.0}m | 盆底坡度<={:.1}° | 围限抬升>={:.0}m | 内部起伏<={:.0}m | 宽谷宽>={:.0}m | 坡度守卫<={:.1}°\n\n",
        rep.params.hill_elev_max_m,
        rep.params.hill_relief_max_m,
        rep.params.basin_min_ha,
        rep.params.basin_min_width_m,
        rep.params.basin_floor_slope_deg,
        rep.params.basin_rim_rise_m,
        rep.params.basin_max_inner_relief_m,
        rep.params.wide_valley_min_width_m,
        rep.params.basin_slope_guard_deg
    ));
    s.push_str("类别统计 (编码 名称 隶属度F 像元数 面积km² 占比% 斑块数 中位ha):\n");
    for r in &rep.by_class {
        s.push_str(&format!(
            "  {} {:<6} {:.2} {:>11} {:>10.4} {:>7.3} {:>7} {:>8.3}\n",
            r.code, r.name, r.membership_f, r.pixels, r.area_km2, r.pct, r.patches, r.median_patch_ha
        ));
    }
    s.push_str(&format!(
        "\n总有效像元: {} ({:.4} km²) | 总斑块: {}\n",
        rep.total_valid_px, rep.total_valid_km2, rep.total_patches
    ));
    s.push_str(&format!(
        "盆地对象: 总 {} (山间 {}, 宽谷 {}) | 窄臂剪除 {:.2} ha | 拒绝(小面积 {}, 窄喉 {}, 低围限 {}, 内部起伏 {}, 倾斜 {}, 未围合 {})\n",
        rep.basin_objects.total,
        rep.basin_objects.ib,
        rep.basin_objects.wv,
        rep.basin_objects.pruned_ha,
        rep.basin_objects.rejected.small,
        rep.basin_objects.rejected.narrow,
        rep.basin_objects.rejected.low_rim,
        rep.basin_objects.rejected.inner_relief,
        rep.basin_objects.rejected.tilted,
        rep.basin_objects.rejected.not_enclosed
    ));
    if let Some(mr) = rep.basin_objects.mean_r_ring_m {
        s.push_str(&format!(
            "自适应外环 R_ring 范围: [{:.0}, {:.0}] m | 均值: {:.1} m\n",
            rep.basin_objects.adaptive_r_ring_range_m[0],
            rep.basin_objects.adaptive_r_ring_range_m[1],
            mr
        ));
    }
    s.push_str(&format!(
        "阶段耗时: L1宏观={:.3}s | L2坡位={:.3}s | L1B盆地={:.3}s | 拼装正则={:.3}s | 栅格总计={:.3}s\n",
        rep.timings_s.level1_macro_s,
        rep.timings_s.level2_hrel_s,
        rep.timings_s.level1_basin_s,
        rep.timings_s.assemble_reg_s,
        rep.timings_s.grid_total_s
    ));
    s
}

// =============================================================================
// Level-3 图斑核环精判核心 API（核心×0.70 + ±90 m 环×0.30 + 坡度守卫 + 最小期望风险）
// =============================================================================

#[derive(Debug, Clone)]
pub struct ParcelFeatures {
    pub h_rel_core: f64,
    pub h_rel_ring: f64,
    pub z_macro_core: f64,
    pub z_macro_ring: f64,
    pub rel_macro_core: f64,
    pub rel_macro_ring: f64,
    pub tpi300_core: f64,
    pub tpi1800_core: f64,
    pub slp_core_deg: f64,
    /// 核心像元 1..=8 占比（下标 1..=8）
    pub p_core: [f64; 9],
    /// ±90 m 语境环 1..=8 占比（下标 1..=8）
    pub p_ring: [f64; 9],
    pub is_subpixel: bool,
    pub n_valid_px: usize,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ParcelClassification {
    pub code: u8,
    pub name: &'static str,
    pub confidence: f64,
    pub needs_review: bool,
    pub guard_intercepted: bool,
    pub hc05_summit: bool,
    pub h_rel_fused: f64,
    pub review_reasons: Vec<String>,
}

/// 基于西南区隶属度代价矩阵 `C_ij = |F_i - F_j|` 的最小期望风险决策。
pub fn min_expected_risk_choice(probs: &[(u8, f64)]) -> (u8, f64) {
    let total: f64 = probs.iter().map(|&(_, p)| p.max(0.0)).sum();
    if total <= 0.0 || probs.is_empty() {
        let mid = probs
            .get(probs.len() / 2)
            .map(|&(c, _)| c)
            .unwrap_or(7);
        return (mid, 0.35);
    }
    let norm: Vec<(u8, f64)> = probs.iter().map(|&(c, p)| (c, p.max(0.0) / total)).collect();
    let mut best_c = norm[0].0;
    let mut best_risk = f64::INFINITY;
    for &(ci, _) in &norm {
        let fi = MEMBERSHIP_F[ci as usize];
        let risk: f64 = norm
            .iter()
            .map(|&(cj, pj)| pj * (fi - MEMBERSHIP_F[cj as usize]).abs())
            .sum();
        if risk < best_risk - 1e-12 {
            best_risk = risk;
            best_c = ci;
        }
    }
    let conf = norm
        .iter()
        .find(|&&(c, _)| c == best_c)
        .map(|&(_, p)| p)
        .unwrap_or(0.0);
    (best_c, conf)
}

/// 对单个图斑执行 Level-3 核环协同精判（与 Python `_classify_parcels_from_grid` 数值逻辑严格一致）。
pub fn classify_parcel_features(f: &ParcelFeatures, params: &ProtoBParams) -> ParcelClassification {
    let h_rel_fused = (0.70 * f.h_rel_core + 0.30 * f.h_rel_ring).clamp(0.0, 1.0);
    let z_macro_fused = 0.70 * f.z_macro_core + 0.30 * f.z_macro_ring;
    let rel_macro_fused = 0.70 * f.rel_macro_core + 0.30 * f.rel_macro_ring;
    let mut p_grid = [0f64; 9];
    for (c, pg) in p_grid.iter_mut().enumerate().skip(1) {
        *pg = 0.70 * f.p_core[c] + 0.30 * f.p_ring[c];
    }

    let is_hill_p = z_macro_fused < params.hill_elev_max_m
        && rel_macro_fused <= params.hill_relief_max_m;
    let is_hc05_summit = h_rel_fused > 0.65
        && f.slp_core_deg < 6.0
        && (f.tpi1800_core > 10.0 || f.tpi300_core > 10.0);

    let basin_core_share = f.p_core[1] + f.p_core[2];
    let basin_fused_share = p_grid[1] + p_grid[2];
    let mut intercepted = false;
    let mut review_reasons = Vec::new();
    let mut final_code: u8;
    let final_conf: f64;

    if is_hc05_summit {
        final_code = if is_hill_p { 5 } else { 8 };
        let dist_b = (h_rel_fused - 2.0 / 3.0).abs();
        final_conf = (0.72 + (dist_b * 0.9).min(0.24)).clamp(0.55, 0.98);
    } else if !is_hill_p
        && (basin_core_share >= 0.50 || (basin_fused_share >= 0.55 && basin_core_share >= 0.35))
    {
        if f.slp_core_deg <= params.basin_slope_guard_deg {
            let ib_share = 0.70 * f.p_core[1] + 0.30 * f.p_ring[1];
            let wv_share = 0.70 * f.p_core[2] + 0.30 * f.p_ring[2];
            final_code = if ib_share >= wv_share { 1 } else { 2 };
            final_conf = (0.50
                + 0.45
                    * basin_core_share.max(basin_fused_share)
                    * (1.0 - (f.slp_core_deg - 3.0).max(0.0) / 18.0))
                .clamp(0.45, 0.99);
        } else {
            intercepted = true;
            final_code = 6;
            final_conf = (0.55 + 0.25 * (1.0 - (h_rel_fused - 0.22).abs())).clamp(0.45, 0.85);
            review_reasons.push(format!(
                "盆地坡度守卫拦截(坡度{:.2}°>{:.1}°→山地坡下)",
                f.slp_core_deg, params.basin_slope_guard_deg
            ));
        }
    } else {
        let domain_codes: [u8; 3] = if is_hill_p { [3, 4, 5] } else { [6, 7, 8] };
        let centers = [1.0 / 6.0, 0.5, 5.0 / 6.0];
        let sigma_h = 0.19;
        let mut probs = Vec::with_capacity(3);
        for (code, ctr) in domain_codes.into_iter().zip(centers.into_iter()) {
            let like_h = (-0.5 * ((h_rel_fused - ctr) / sigma_h).powi(2)).exp();
            let mut pr = 0.55 * like_h + 0.45 * p_grid[code as usize];
            if is_hill_p && code == 3 && f.slp_core_deg <= 6.5 && h_rel_fused <= 0.42 {
                pr += 0.45;
            }
            probs.push((code, pr));
        }
        let (chosen, mut post_conf) = min_expected_risk_choice(&probs);
        final_code = chosen;
        if final_code == 8 {
            let strong_upper =
                h_rel_fused >= 0.64 && (f.tpi300_core >= -2.0 || p_grid[8] >= 0.50);
            if !strong_upper {
                final_code = 7;
                post_conf = post_conf.clamp(0.42, 0.60);
                review_reasons.push("山地坡上证据不足，安全回退山地坡中".into());
            }
        }
        let dist_b = (h_rel_fused - 1.0 / 3.0)
            .abs()
            .min((h_rel_fused - 2.0 / 3.0).abs());
        let margin_boost = (dist_b * 0.9).min(0.25);
        final_conf = (0.75 * post_conf + margin_boost).clamp(0.15, 0.99);

        if !f.is_subpixel && f.n_valid_px >= 4 {
            let mut f_min = f64::INFINITY;
            let mut f_max = f64::NEG_INFINITY;
            let mut major_cnt = 0usize;
            for (c, &mf) in MEMBERSHIP_F.iter().enumerate().skip(1) {
                if f.p_core[c] >= 0.25 {
                    major_cnt += 1;
                    f_min = f_min.min(mf);
                    f_max = f_max.max(mf);
                }
            }
            if major_cnt >= 2 && (f_max - f_min) >= 0.20 {
                review_reasons.push("大图斑跨高代价坡位界".into());
            }
        }
    }

    if final_conf < REVIEW_CONF_THRESHOLD {
        review_reasons.push(format!(
            "低置信({final_conf:.2}<{REVIEW_CONF_THRESHOLD:.2})"
        ));
    }
    let needs_review = !review_reasons.is_empty();
    ParcelClassification {
        code: final_code,
        name: class_name(final_code),
        confidence: (final_conf * 10_000.0).round() / 10_000.0,
        needs_review,
        guard_intercepted: intercepted,
        hc05_summit: is_hc05_summit,
        h_rel_fused: (h_rel_fused * 10_000.0).round() / 10_000.0,
        review_reasons,
    }
}

/// 从已计算的 `ProtoBGridResult` 窗口直接抽取像元级图斑特征并执行 Level-3 精判。
#[allow(clippy::too_many_arguments)]
pub fn classify_parcel_from_grid(
    grid: &ProtoBGridResult,
    z_m: &[f32],
    valid: &[bool],
    rows: usize,
    cols: usize,
    px: f64,
    py: f64,
    r0: usize,
    r1: usize,
    c0: usize,
    c1: usize,
    params: &ProtoBParams,
) -> Option<ParcelClassification> {
    if r0 >= r1 || c0 >= c1 || r1 > rows || c1 > cols {
        return None;
    }
    let wf = grid.work_factor.max(1);
    let sample_field = |arr: &[f32], y: usize, x: usize| -> f64 {
        if grid.fields_at_work_res {
            sample_bilinear_at_point(arr, grid.work_width, grid.work_height, y, x, wf) as f64
        } else {
            arr[y * cols + x] as f64
        }
    };
    let slope_raw = slope_deg_anisotropic(z_m, cols, rows, py, px);

    let mut n_core = 0usize;
    let mut hr_c = 0.0;
    let mut zm_c = 0.0;
    let mut rm_c = 0.0;
    let mut t3_c = 0.0;
    let mut t18_c = 0.0;
    let mut sl_c = 0.0;
    let mut bc_core = [0usize; 9];
    for y in r0..r1 {
        for x in c0..c1 {
            let i = y * cols + x;
            if !valid[i] {
                continue;
            }
            n_core += 1;
            hr_c += sample_field(&grid.h_rel, y, x);
            zm_c += sample_field(&grid.z_macro, y, x);
            rm_c += sample_field(&grid.rel_macro, y, x);
            t3_c += sample_field(&grid.tpi300, y, x);
            t18_c += sample_field(&grid.tpi1800, y, x);
            sl_c += slope_raw[i] as f64;
            let cls = grid.class_grid[i] as usize;
            if (1..=8).contains(&cls) {
                bc_core[cls] += 1;
            }
        }
    }
    if n_core == 0 {
        return None;
    }

    let ry_pad = (90.0 / py).ceil() as usize;
    let rx_pad = (90.0 / px).ceil() as usize;
    let rr0 = r0.saturating_sub(ry_pad);
    let rr1 = (r1 + ry_pad).min(rows);
    let rc0 = c0.saturating_sub(rx_pad);
    let rc1 = (c1 + rx_pad).min(cols);
    let mut n_ring = 0usize;
    let mut hr_r = 0.0;
    let mut zm_r = 0.0;
    let mut rm_r = 0.0;
    let mut bc_ring = [0usize; 9];
    for y in rr0..rr1 {
        for x in rc0..rc1 {
            let i = y * cols + x;
            if !valid[i] {
                continue;
            }
            n_ring += 1;
            hr_r += sample_field(&grid.h_rel, y, x);
            zm_r += sample_field(&grid.z_macro, y, x);
            rm_r += sample_field(&grid.rel_macro, y, x);
            let cls = grid.class_grid[i] as usize;
            if (1..=8).contains(&cls) {
                bc_ring[cls] += 1;
            }
        }
    }
    let inv_c = 1.0 / n_core as f64;
    let mut p_core = [0f64; 9];
    let mut p_ring = [0f64; 9];
    let inv_r = if n_ring > 0 { 1.0 / n_ring as f64 } else { inv_c };
    for c in 1..=8 {
        p_core[c] = bc_core[c] as f64 * inv_c;
        p_ring[c] = if n_ring > 0 {
            bc_ring[c] as f64 * inv_r
        } else {
            p_core[c]
        };
    }
    let feat = ParcelFeatures {
        h_rel_core: hr_c * inv_c,
        h_rel_ring: if n_ring > 0 { hr_r * inv_r } else { hr_c * inv_c },
        z_macro_core: zm_c * inv_c,
        z_macro_ring: if n_ring > 0 { zm_r * inv_r } else { zm_c * inv_c },
        rel_macro_core: rm_c * inv_c,
        rel_macro_ring: if n_ring > 0 { rm_r * inv_r } else { rm_c * inv_c },
        tpi300_core: t3_c * inv_c,
        tpi1800_core: t18_c * inv_c,
        slp_core_deg: sl_c * inv_c,
        p_core,
        p_ring,
        is_subpixel: n_core <= 1,
        n_valid_px: n_core,
    };
    Some(classify_parcel_features(&feat, params))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grey_open_close_even_kernel_zero_drift() {
        let w = 16usize;
        let h = 16usize;
        let mut ridge = vec![0.0f32; w * h];
        let mut pit = vec![10.0f32; w * h];
        for y in 5..11 {
            for x in 5..11 {
                ridge[y * w + x] = 10.0;
                pit[y * w + x] = 0.0;
            }
        }
        // 偶数核 k=6: 对齐 SciPy (erode origin=0, dilate origin=-1)，6x6 平台开/闭运算保持原位零漂移
        let opened = grey_opening_2d(&ridge, w, h, 6);
        let closed = grey_closing_2d(&pit, w, h, 6);
        assert_eq!(opened, ridge, "偶数核 grey_opening_2d 发生偏移");
        assert_eq!(closed, pit, "偶数核 grey_closing_2d 发生偏移");

        // 单个 2x2 峰被 k=6 开运算完整削平，单个 2x2 坑被 k=6 闭运算完整填平
        let mut spike = vec![0.0f32; w * h];
        let mut hole = vec![10.0f32; w * h];
        for y in 7..9 {
            for x in 7..9 {
                spike[y * w + x] = 10.0;
                hole[y * w + x] = 0.0;
            }
        }
        assert!(grey_opening_2d(&spike, w, h, 6).iter().all(|&v| v == 0.0));
        assert!(grey_closing_2d(&hole, w, h, 6).iter().all(|&v| v == 10.0));
    }
}
