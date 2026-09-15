//! 三源融合坡位: 水文位置 q_hydro + 单元位置 q_unit + 细尺度 NTPI。
//!
//! 极端坡位(上/下)必须至少两项独立证据一致且无反向证据; 其余归坡中。
//! 隶属度用于清理代价, 确定性分类按证据门槛。

use crate::error::{CoreError, Result};
use crate::fine_position::FinePositionEvidence;
use crate::geomorphon::Landform;

/// 三级坡位(内部序; 组合层映射到最终编码 3-8)
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SlopePosition {
    Lower = 1,
    Middle = 2,
    Upper = 3,
}

/// 融合输入(借用切片; 长度必须一致)
pub struct FusedPositionInput<'a> {
    pub q_hydro: &'a [f32],
    pub q_unit: &'a [f32],
    pub fine: &'a FinePositionEvidence,
    pub valid: &'a [bool],
}

/// 融合隶属度产品
#[derive(Debug, Clone)]
pub struct FusedMemberships {
    pub upper: Vec<f32>,
    pub middle: Vec<f32>,
    pub lower: Vec<f32>,
    pub raw: Vec<SlopePosition>,
    pub confidence: Vec<f32>,
    pub q_fused: Vec<f32>,
    /// 支持极端判定的独立证据数(0..4)
    pub corroboration_count: Vec<u8>,
}

#[inline]
fn sigmoid(x: f32) -> f32 {
    1.0 / (1.0 + (-x).exp())
}

/// 加权融合: 0.45/0.35/0.20, 缺失源按剩余权重归一
fn weighted_q(qh: f32, qu: f32, qf: f32) -> f32 {
    let mut weighted = 0.0;
    let mut weight = 0.0;
    for (q, w) in [(qh, 0.45), (qu, 0.35), (qf, 0.20)] {
        if q.is_finite() {
            weighted += q * w;
            weight += w;
        }
    }
    if weight > 0.0 {
        (weighted / weight).clamp(0.0, 1.0)
    } else {
        f32::NAN
    }
}

/// 三源融合分类。
///
/// 确定性坡上: q_fused>=0.68 且上指标>=2 且下指标=0;
/// 确定性坡下: q_fused<=0.32 且下指标>=2 且上指标=0; 其余坡中。
/// 置信度 = 最大-次大隶属, 缺源折减 40%。
pub fn classify_fused_positions(input: FusedPositionInput<'_>) -> Result<FusedMemberships> {
    let FusedPositionInput {
        q_hydro,
        q_unit,
        fine,
        valid,
    } = input;
    let n = valid.len();
    if q_hydro.len() != n {
        return Err(CoreError::Invalid(format!(
            "q_hydro 长度 {} 与 valid {} 不一致",
            q_hydro.len(),
            n
        )));
    }
    if q_unit.len() != n {
        return Err(CoreError::Invalid(format!(
            "q_unit 长度 {} 与 valid {} 不一致",
            q_unit.len(),
            n
        )));
    }
    if fine.normalized_tpi.len() != n || fine.q_fine.len() != n || fine.fine_form.len() != n {
        return Err(CoreError::Invalid(
            "fine_position 证据场长度与 valid 不一致".into(),
        ));
    }
    let mut out = FusedMemberships {
        upper: vec![0.0; n],
        middle: vec![0.0; n],
        lower: vec![0.0; n],
        raw: vec![SlopePosition::Middle; n],
        confidence: vec![0.0; n],
        q_fused: vec![f32::NAN; n],
        corroboration_count: vec![0; n],
    };
    for i in 0..n {
        if !valid[i] {
            continue;
        }
        let qh = q_hydro[i];
        let qu = q_unit[i];
        let qf = fine.q_fine[i];
        let ntpi = fine.normalized_tpi[i];
        let form = fine.fine_form[i];
        let q_fused = weighted_q(qh, qu, qf);
        out.q_fused[i] = q_fused;
        if !q_fused.is_finite() {
            out.middle[i] = 1.0;
            continue;
        }
        // 独立指标
        let upper_ind = [
            qh.is_finite() && qh >= 0.65,
            qu.is_finite() && qu >= 0.70,
            ntpi.is_finite() && ntpi >= 0.50,
            matches!(form, Landform::Peak | Landform::Ridge | Landform::Shoulder | Landform::Spur),
        ];
        let lower_ind = [
            qh.is_finite() && qh <= 0.35,
            qu.is_finite() && qu <= 0.30,
            ntpi.is_finite() && ntpi <= -0.50,
            matches!(form, Landform::Hollow | Landform::Footslope | Landform::Valley | Landform::Pit),
        ];
        let upper_count = upper_ind.iter().filter(|&&b| b).count() as u8;
        let lower_count = lower_ind.iter().filter(|&&b| b).count() as u8;
        // 确定性分类
        let missing_source = !qh.is_finite() || !qu.is_finite() || !qf.is_finite();
        if q_fused >= 0.68 && upper_count >= 2 && lower_count == 0 {
            out.raw[i] = SlopePosition::Upper;
            out.corroboration_count[i] = upper_count;
        } else if q_fused <= 0.32 && lower_count >= 2 && upper_count == 0 {
            out.raw[i] = SlopePosition::Lower;
            out.corroboration_count[i] = lower_count;
        } else {
            out.raw[i] = SlopePosition::Middle;
            out.corroboration_count[i] = upper_count.max(lower_count);
        }
        // 连续隶属度(清理代价用)
        let conflict =
            upper_count > 0 && lower_count > 0 || (upper_count < 2 && lower_count < 2);
        let mut u = sigmoid((q_fused - 0.68) / 0.08) * (0.5 + 0.125 * upper_count as f32);
        let mut l = sigmoid((0.32 - q_fused) / 0.08) * (0.5 + 0.125 * lower_count as f32);
        let mut m = (-((q_fused - 0.50) / 0.26).powi(2)).exp()
            + if conflict { 0.25 } else { 0.0 };
        let sum = u + m + l;
        if sum > 0.0 {
            u /= sum;
            m /= sum;
            l /= sum;
        }
        out.upper[i] = u;
        out.middle[i] = m;
        out.lower[i] = l;
        let mut s = [u, m, l];
        s.sort_by(|a, b| b.partial_cmp(a).unwrap());
        let conf = (s[0] - s[1]).clamp(0.0, 1.0);
        out.confidence[i] = if missing_source { conf * 0.6 } else { conf };
    }
    Ok(out)
}
