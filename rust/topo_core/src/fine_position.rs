//! 原生分辨率细尺度标准化 TPI(50-250 m 六层)与细形态证据。
//!
//! 积分图(summed-area table)逐半径顺序计算均值/标准差, 不同时保存
//! 六层; NTPI=(z-mean)/(std+0.1), q_fine=0.5+0.25*tanh(NTPI);
//! 低置信或强 NTPI 处用原生 geomorphon 替换粗层形态。

use crate::error::{CoreError, Result};
use crate::geomorphon::{geomorphon_pattern, pattern_to_landform, Landform};
use crate::input::RasterShape;
use crate::terrain::slope_horn_degrees;
use rayon::prelude::*;

/// 细尺度半径族(米)
pub const FINE_RADII_M: [f64; 6] = [50.0, 75.0, 100.0, 150.0, 200.0, 250.0];

/// 细尺度位置证据产品
#[derive(Debug, Clone)]
pub struct FinePositionEvidence {
    pub normalized_tpi: Vec<f32>,
    pub q_fine: Vec<f32>,
    pub slope_deg: Vec<f32>,
    pub selected_radius_m: Vec<f32>,
    pub fine_form: Vec<Landform>,
    pub strong_upper: Vec<bool>,
    pub strong_lower: Vec<bool>,
}

/// 构建原生细尺度证据:
/// - r_fine = clip(0.15*R*, 50, 250) m, 逐像元取最近半径层;
/// - 窗内有效像元占比 < 80% 时该层无效(NaN);
/// - coarse_confidence<0.55 或 |NTPI|>=0.50 处重算原生 geomorphon。
pub fn build_fine_position(
    dem: &[f32],
    valid: &[bool],
    shape: RasterShape,
    adaptive_scale_m: &[f32],
    coarse_confidence: &[f32],
    coarse_form_native: &[Landform],
) -> Result<FinePositionEvidence> {
    let w = shape.width;
    let h = shape.height;
    let n = w * h;
    if dem.len() != n || valid.len() != n {
        return Err(CoreError::Invalid("fine_position: 输入长度与网格不一致".into()));
    }
    if adaptive_scale_m.len() != n
        || coarse_confidence.len() != n
        || coarse_form_native.len() != n
    {
        return Err(CoreError::Invalid(
            "fine_position: 上采样证据场长度与网格不一致".into(),
        ));
    }
    // 每像元最近半径层索引
    let nearest: Vec<u8> = (0..n)
        .map(|i| {
            let r_fine = (0.15 * adaptive_scale_m[i] as f64).clamp(50.0, 250.0);
            let mut best = 0u8;
            let mut bd = f64::INFINITY;
            for (k, &r) in FINE_RADII_M.iter().enumerate() {
                let d = (r - r_fine).abs();
                if d < bd {
                    bd = d;
                    best = k as u8;
                }
            }
            best
        })
        .collect();

    let mut normalized_tpi = vec![f32::NAN; n];
    let mut selected_radius_m = vec![0f32; n];
    // Float64 积分图(值/平方/有效计数)
    let mut sum = vec![0f64; (w + 1) * (h + 1)];
    let mut sq = vec![0f64; (w + 1) * (h + 1)];
    let mut cnt = vec![0u32; (w + 1) * (h + 1)];
    for y in 0..h {
        for x in 0..w {
            let i = y * w + x;
            let v = if valid[i] && dem[i].is_finite() {
                dem[i] as f64
            } else {
                0.0
            };
            let c = (valid[i] && dem[i].is_finite()) as u32;
            sum[(y + 1) * (w + 1) + x + 1] = v + sum[y * (w + 1) + x + 1] + sum[(y + 1) * (w + 1) + x] - sum[y * (w + 1) + x];
            sq[(y + 1) * (w + 1) + x + 1] = v * v + sq[y * (w + 1) + x + 1] + sq[(y + 1) * (w + 1) + x] - sq[y * (w + 1) + x];
            cnt[(y + 1) * (w + 1) + x + 1] = c + cnt[y * (w + 1) + x + 1] + cnt[(y + 1) * (w + 1) + x] - cnt[y * (w + 1) + x];
        }
    }
    let rect = |tab: &[f64], x0: usize, y0: usize, x1: usize, y1: usize| -> f64 {
        tab[(y1 + 1) * (w + 1) + x1 + 1] - tab[y0 * (w + 1) + x1 + 1] - tab[(y1 + 1) * (w + 1) + x0] + tab[y0 * (w + 1) + x0]
    };
    let rect_u32 = |tab: &[u32], x0: usize, y0: usize, x1: usize, y1: usize| -> u32 {
        tab[(y1 + 1) * (w + 1) + x1 + 1] - tab[y0 * (w + 1) + x1 + 1] - tab[(y1 + 1) * (w + 1) + x0] + tab[y0 * (w + 1) + x0]
    };
    for (k, &radius) in FINE_RADII_M.iter().enumerate() {
        let r = ((radius / shape.resolution_m).round() as i64).max(1);
        for y in 0..h {
            let y0 = y.saturating_sub(r as usize);
            let y1 = (y + r as usize).min(h - 1);
            for x in 0..w {
                let i = y * w + x;
                if nearest[i] != k as u8 || !valid[i] || !dem[i].is_finite() {
                    continue;
                }
                // 图幅边缘的截断窗不对称, NTPI 失真: 距边不足所选
                // 半径的像元无完整窗 -> 无细证据(融合退两源)
                if (y as i64) < r || (h as i64 - 1 - y as i64) < r
                    || (x as i64) < r || (w as i64 - 1 - x as i64) < r
                {
                    continue;
                }
                let x0 = x.saturating_sub(r as usize);
                let x1 = (x + r as usize).min(w - 1);
                let cells = rect_u32(&cnt, x0, y0, x1, y1);
                let window = ((x1 - x0 + 1) * (y1 - y0 + 1)) as u32;
                if cells * 5 < window * 4 {
                    continue; // 有效占比 < 80%
                }
                let s = rect(&sum, x0, y0, x1, y1);
                let s2 = rect(&sq, x0, y0, x1, y1);
                let m = s / cells as f64;
                let var = (s2 / cells as f64 - m * m).max(0.0);
                let std = var.sqrt();
                normalized_tpi[i] = ((dem[i] as f64 - m) / (std + 0.1)) as f32;
                selected_radius_m[i] = radius as f32;
            }
        }
    }
    let q_fine: Vec<f32> = normalized_tpi
        .iter()
        .map(|&t| {
            if t.is_finite() {
                0.5 + 0.25 * t.tanh()
            } else {
                f32::NAN
            }
        })
        .collect();
    let slope_deg = slope_horn_degrees(dem, w, h, shape.resolution_m);

    // 细形态: 初始继承粗层; 低置信或强 NTPI 处重算原生 geomorphon
    let mut fine_form = coarse_form_native.to_vec();
    let need_native: Vec<bool> = (0..n)
        .into_par_iter()
        .map(|i| {
            !valid[i]
                || coarse_confidence[i] < 0.55
                || normalized_tpi[i].is_finite() && normalized_tpi[i].abs() >= 0.50
        })
        .collect();
    let rows: Vec<Vec<Landform>> = (0..h)
        .into_par_iter()
        .map(|y| {
            let mut row = vec![Landform::Flat; w];
            for (x, cell) in row.iter_mut().enumerate() {
                let i = y * w + x;
                if need_native[i] && valid[i] {
                    let search = selected_radius_m[i].max(50.0) as f64;
                    let skip = (10.0f64).max(0.05 * search);
                    let pat = geomorphon_pattern(
                        dem, w, h, shape.resolution_m, x, y, search, skip, 3.0,
                    );
                    *cell = pattern_to_landform(&pat);
                }
            }
            row
        })
        .collect();
    for y in 0..h {
        for x in 0..w {
            if need_native[y * w + x] && valid[y * w + x] {
                fine_form[y * w + x] = rows[y][x];
            }
        }
    }
    let strong_upper: Vec<bool> = normalized_tpi
        .iter()
        .map(|t| t.is_finite() && *t >= 0.50)
        .collect();
    let strong_lower: Vec<bool> = normalized_tpi
        .iter()
        .map(|t| t.is_finite() && *t <= -0.50)
        .collect();
    Ok(FinePositionEvidence {
        normalized_tpi,
        q_fine,
        slope_deg,
        selected_radius_m,
        fine_form,
        strong_upper,
        strong_lower,
    })
}
