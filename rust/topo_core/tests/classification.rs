//! 分类契约测试
//!
//! 使用共享合成夹具。: 模糊隶属度、置信度与确定性坡位(Task 11 后扩展组合与清理)。

mod common;

use topo_core::fine_position::FinePositionEvidence;
use topo_core::geomorphon::Landform;
use topo_core::slope_position::{classify_fused_positions, FusedMemberships, FusedPositionInput, SlopePosition};

// ---------------- Task 11: 编码组合与受约束清理 ----------------

use common::full_chain;
use topo_core::basin::{detect_basins, BasinConfig};
use topo_core::pipeline::{BasinTendency};
use topo_core::postprocess::{compose_codes, constrained_cleanup};

/// 组合规则: 盆地优先=1; 丘陵(<500m) 下/中/上=5/4/3; 山地 8/7/6;
/// 无效=0; 保留码 2 永不出现
#[test]
fn compose_codes_basin_overrides_and_elevation_split() {
    let w = 8usize;
    let h = 4usize;
    let n = w * h;
    let mut elevation = vec![400.0f32; n]; // 上半幅丘陵
    for y in 2..4 {
        for x in 0..w {
            elevation[y * w + x] = 600.0; // 下半幅山地
        }
    }
    let valid = vec![true; n];
    let basin = topo_core::basin::BasinResult {
        candidate: vec![false; n],
        core: vec![false; n],
        mask: {
            let mut m = vec![false; n];
            m[0] = true;
            m[1] = true;
            m
        },
        objects: vec![],
        object_id: vec![0; n],
        closed_candidate: vec![false; n],
        open_valley_candidate: vec![false; n],
    };
    let mut positions = fused_stub(&vec![0.2; n], topo_core::geomorphon::Landform::Valley);
    // 全部 Lower(fused stub 已然), 指定像元覆写 Upper/Middle/Lower
    // 上: index 2 丘陵 Upper / index 2+w 山地 Lower / index 2+2w 山地 Middle
    positions.raw[2] = SlopePosition::Upper;
    positions.raw[2 + 2 * w] = SlopePosition::Lower;
    positions.raw[2 + 3 * w] = SlopePosition::Middle;
    let fc = compose_codes(&elevation, &valid, &basin, &positions, 500.0).unwrap();
    // 盆地覆盖(index 0/1)
    assert_eq!(fc.terrain[0], 1);
    assert_eq!(fc.terrain[1], 1);
    // 丘陵(400m): 上3
    assert_eq!(fc.terrain[2], 3);
    // 山地(600m): 下8 / 中7
    assert_eq!(fc.terrain[2 + 2 * w], 8);
    assert_eq!(fc.terrain[2 + 3 * w], 7);
    // 保留码
    assert!(!fc.terrain.contains(&2), "保留码 2 不得出现");
    // 亚类独立: 山地行亚类=低山(3), 丘陵行=低丘(1)
    assert_eq!(fc.geomorph_subclass[2 + 2 * w], 3);
    assert_eq!(fc.geomorph_subclass[2], 1);
    // NoData
    let mut valid2 = valid.clone();
    valid2[5] = false;
    let fc2 = compose_codes(&elevation, &valid2, &basin, &positions, 500.0).unwrap();
    assert_eq!(fc2.terrain[5], 0);
}

/// 单像元斑贴着山脊时, 清理不得把它搬到脊对侧
#[test]
fn cleanup_never_crosses_ridge_barrier() {
    let (dem, _) = common::v_valley(201, 201, 10.0);
    let (ctx, ridges, units, geom, morph) = full_chain(dem, 201, 201, 10.0);
    let basin = detect_basins_stub(&ctx, &units, &geom, &morph, 66_666.67);
    let mut fc = topo_core::postprocess::FinalClassification {
        terrain: vec![6; ctx.coarse.len()],
        geomorph_subclass: vec![3; ctx.coarse.len()],
        confidence: vec![0.9; ctx.coarse.len()],
    };
    // 在中央谷(两侧山脊之间)放一个 5 类单像元斑
    let cw = ctx.shape.width;
    let mid = cw / 2;
    let spot = 20 * cw + mid;
    fc.terrain[spot] = 5;
    let before_ridge = fc.terrain.clone();
    let pos_low = fused_stub(&vec![0.5; ctx.coarse.len()], topo_core::geomorphon::Landform::Slope);
    constrained_cleanup(&mut fc, &pos_low, &units, &geom, &basin, ctx.shape, 1.0).unwrap();
    // 斑要么保留要么并到同侧相邻类, 山脊另一侧像元不得被改成 5
    for y in 0..ctx.shape.height {
        for x in 0..cw {
            let i = y * cw + x;
            if before_ridge[i] == 6 {
                let cross_ridge = (0..cw).any(|x2| {
                    let between = ridges.mask[(y * cw + ((x + x2) / 2))] && units.ridge_mask[y * cw + ((x + x2) / 2)];
                    between && fc.terrain[i] == 5
                });
                assert!(!cross_ridge, "像元 {i} 跨脊被清理成 5");
            }
        }
    }
}

fn fused_stub(
    q: &[f32],
    form: topo_core::geomorphon::Landform,
) -> FusedMemberships {
    let n = q.len();
    let fine = topo_core::fine_position::FinePositionEvidence {
        normalized_tpi: vec![f32::NAN; n],
        q_fine: vec![f32::NAN; n],
        slope_deg: vec![10.0; n],
        selected_radius_m: vec![f32::NAN; n],
        fine_form: vec![form; n],
        strong_upper: vec![false; n],
        strong_lower: vec![false; n],
    };
    classify_fused_positions(FusedPositionInput {
        q_hydro: q,
        q_unit: q,
        fine: &fine,
        valid: &vec![true; n],
    })
    .unwrap()
}

/// 500 条确定性脊→谷轨迹在受约束清理后 >=95% 满足单调顺序
#[test]
fn traces_monotonic_after_constrained_cleanup() {
    let (dem, _) = common::nested_ridges(513, 513, 10.0);
    let (ctx, ridges, units, geom, morph) = full_chain(dem, 513, 513, 10.0);
    let basin = detect_basins_stub(&ctx, &units, &geom, &morph, 66_666.67);
    let fine_stub = topo_core::fine_position::FinePositionEvidence {
        normalized_tpi: vec![f32::NAN; ctx.coarse.len()],
        q_fine: vec![f32::NAN; ctx.coarse.len()],
        slope_deg: morph.slope_deg.clone(),
        selected_radius_m: vec![f32::NAN; ctx.coarse.len()],
        fine_form: morph.form.clone(),
        strong_upper: vec![false; ctx.coarse.len()],
        strong_lower: vec![false; ctx.coarse.len()],
    };
    let positions = classify_fused_positions(FusedPositionInput {
        q_hydro: &geom.q_hydro,
        q_unit: &geom.q_unit,
        fine: &fine_stub,
        valid: &ctx.valid,
    })
    .unwrap();
    let mut fc = compose_codes(&ctx.coarse, &ctx.valid, &basin, &positions, 500.0).unwrap();
    constrained_cleanup(&mut fc, &positions, &units, &geom, &basin, ctx.shape, 1.0).unwrap();
    let cw = ctx.shape.width;
    let rank = |c: u8| match c {
        3 | 6 => 2i32,
        4 | 7 => 1,
        5 | 8 | 1 => 0,
        _ => -1,
    };
    // 轨迹: 从每个脊像元沿 dv 递减步进至谷锚/无进展
    let mut traces = Vec::new();
    'seeds: for s in 0..ctx.coarse.len() {
        if !ridges.mask[s] || !ctx.valid[s] {
            continue;
        }
        if traces.len() >= 500 {
            break 'seeds;
        }
        let mut trace = vec![s];
        let mut cur = s;
        loop {
            let x = (cur % cw) as i64;
            let y = (cur / cw) as i64;
            let mut next = None;
            let mut best_dv = geom.distance_to_valley_m[cur];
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
                if nx < 0 || ny < 0 || nx >= cw as i64 || ny >= ctx.shape.height as i64 {
                    continue;
                }
                let j = (ny as usize) * cw + nx as usize;
                if !ctx.valid[j] || trace.contains(&j) {
                    continue;
                }
                let dv = geom.distance_to_valley_m[j];
                if dv.is_finite() && dv < best_dv {
                    best_dv = dv;
                    next = Some(j);
                }
            }
            match next {
                Some(j) => {
                    trace.push(j);
                    cur = j;
                }
                None => break,
            }
        }
        if trace.len() >= 5 {
            traces.push(trace);
        }
    }
    assert!(traces.len() >= 500, "轨迹不足 500: {}", traces.len());
    let mut monotonic = 0usize;
    for trace in &traces {
        let mut prev = 2i32;
        let mut ok = true;
        for &i in trace {
            let r = rank(fc.terrain[i]);
            if r < 0 {
                continue;
            }
            if r > prev {
                ok = false;
                break;
            }
            prev = r;
        }
        if ok {
            monotonic += 1;
        }
    }
    let rate = monotonic as f64 / traces.len() as f64;
    assert!(rate >= 0.95, "单调率 {rate:.3} < 95%");
}

// ---------------- 本轮结构回归: 上/下直接接触 ----------------

/// 复合地形上非屏障处坡上与坡下四邻接 <= 类别边界 1%
#[test]
fn upper_lower_contact_rate_below_one_percent() {
    let t = common::compound_mountain(281, 281, 10.0);
    let valid = vec![true; t.dem.len()];
    let out = topo_core::pipeline::run_arrays_for_test(&t.dem, &valid, t.shape, &Default::default())
        .unwrap();
    let w = t.shape.width;
    let h = t.shape.height;
    let is_upper = |c: u8| matches!(c, 3 | 6);
    let is_lower = |c: u8| matches!(c, 5 | 8);
    let (mut contacts, mut total_edges) = (0usize, 0usize);
    for y in 0..h {
        for x in 0..w {
            let i = y * w + x;
            if x + 1 < w {
                let (a, b) = (out.terrain[i], out.terrain[i + 1]);
                if a != b {
                    total_edges += 1;
                }
                if (is_upper(a) && is_lower(b)) || (is_lower(a) && is_upper(b)) {
                    contacts += 1;
                }
            }
            if y + 1 < h {
                let (a, b) = (out.terrain[i], out.terrain[i + w]);
                if a != b {
                    total_edges += 1;
                }
                if (is_upper(a) && is_lower(b)) || (is_lower(a) && is_upper(b)) {
                    contacts += 1;
                }
            }
        }
    }
    assert!(
        contacts * 100 <= total_edges,
        "上/下直接接触 {}/{} > 1%",
        contacts,
        total_edges
    );
}

// ---------------- Task 6: 三源融合与两证据门槛 ----------------


fn fine_stub(n: usize, ntpi: f32, form: Landform) -> FinePositionEvidence {
    FinePositionEvidence {
        normalized_tpi: vec![ntpi; n],
        q_fine: vec![0.5 + 0.25 * ntpi.tanh(); n],
        slope_deg: vec![10.0; n],
        selected_radius_m: vec![100.0; n],
        fine_form: vec![form; n],
        strong_upper: vec![ntpi >= 0.5; n],
        strong_lower: vec![ntpi <= -0.5; n],
    }
}

fn one(
    qh: f32,
    qu: f32,
    qf: f32,
    ntpi: f32,
    form: topo_core::geomorphon::Landform,
) -> topo_core::slope_position::FusedMemberships {
    let mut f2 = fine_stub(1, ntpi, form);
    f2.q_fine = vec![qf];
    classify_fused_positions(FusedPositionInput {
        q_hydro: &[qh],
        q_unit: &[qu],
        fine: &f2,
        valid: &[true],
    })
    .unwrap()
}

/// 仅一个上指标 -> 坡中
#[test]
fn one_extreme_indicator_is_not_enough() {
    let out = one(0.80, 0.52, 0.52, 0.10, Landform::Slope);
    assert_eq!(out.raw[0], SlopePosition::Middle);
    assert_eq!(out.corroboration_count[0], 1);
}

/// 两个上指标 -> 坡上
#[test]
fn two_upper_indicators_become_upper() {
    let out = one(0.80, 0.72, 0.62, 0.10, Landform::Slope);
    assert_eq!(out.raw[0], SlopePosition::Upper);
    assert!(out.q_fused[0] >= 0.68);
}

/// 两个下指标 -> 坡下
#[test]
fn two_lower_indicators_become_lower() {
    let out = one(0.30, 0.28, 0.35, -0.10, Landform::Slope);
    assert_eq!(out.raw[0], SlopePosition::Lower);
    assert!(out.q_fused[0] <= 0.32);
}

/// 冲突证据 -> 坡中
#[test]
fn conflicting_evidence_stays_middle() {
    // q 高但形态为谷且 NTPI 负
    let out = one(0.85, 0.75, 0.80, 0.10, Landform::Valley);
    assert_eq!(out.raw[0], SlopePosition::Middle);
}

/// 缺一连续源 -> 权重重归一(缺失 q_unit 时结果仍确定)
#[test]
fn missing_source_renormalizes() {
    let fine = fine_stub(1, 0.90, Landform::Peak);
    let out = classify_fused_positions(FusedPositionInput {
        q_hydro: &[0.80],
        q_unit: &[f32::NAN],
        fine: &fine,
        valid: &[true],
    })
    .unwrap();
    // q_fused = (0.80*0.45 + qf*0.20)/(0.65)
    let qf = 0.5 + 0.25 * 0.9f32.tanh();
    let expect = (0.80 * 0.45 + qf * 0.20) / 0.65;
    assert!((out.q_fused[0] - expect).abs() < 1e-4, "{} vs {expect}", out.q_fused[0]);
    assert_eq!(out.raw[0], SlopePosition::Upper); // qh>=0.65 + NTPI>=0.5 + Peak
}

/// 全源缺失 -> 坡中且零置信
#[test]
fn all_sources_missing_returns_middle_zero_confidence() {
    let mut fine = fine_stub(1, 0.0, Landform::Flat);
    fine.q_fine[0] = f32::NAN; // 三连续源全部缺失
    let out = classify_fused_positions(FusedPositionInput {
        q_hydro: &[f32::NAN],
        q_unit: &[f32::NAN],
        fine: &fine,
        valid: &[true],
    })
    .unwrap();
    assert_eq!(out.raw[0], SlopePosition::Middle);
    assert_eq!(out.confidence[0], 0.0);
}

/// 缓冲长度不匹配 -> 明确报错
#[test]
fn mismatched_buffers_error() {
    let fine = fine_stub(2, 0.0, Landform::Flat);
    let err = classify_fused_positions(FusedPositionInput {
        q_hydro: &[0.5],
        q_unit: &[0.5, 0.5],
        fine: &fine,
        valid: &[true, true],
    });
    assert!(err.is_err());
    assert!(err.unwrap_err().to_string().contains("q_hydro"));
}

fn detect_basins_stub(
    ctx: &common::Context,
    units: &topo_core::slope_unit::SlopeUnits,
    geom: &topo_core::slope_unit::SlopeGeometry,
    morph: &topo_core::geomorphon::MorphEvidence,
    min_area: f64,
) -> topo_core::basin::BasinResult {
    let n = ctx.coarse.len();
    let fine_stub = topo_core::fine_position::FinePositionEvidence {
        normalized_tpi: vec![f32::NAN; n],
        q_fine: vec![f32::NAN; n],
        slope_deg: morph.slope_deg.clone(),
        selected_radius_m: vec![f32::NAN; n],
        fine_form: morph.form.clone(),
        strong_upper: vec![false; n],
        strong_lower: vec![false; n],
    };
    let fused = topo_core::slope_position::classify_fused_positions(
        topo_core::slope_position::FusedPositionInput {
            q_hydro: &geom.q_hydro,
            q_unit: &geom.q_unit,
            fine: &fine_stub,
            valid: &ctx.valid,
        },
    )
    .unwrap();
    let slope_stub = topo_core::terrain::slope_horn_degrees(
        &ctx.coarse,
        ctx.shape.width,
        ctx.shape.height,
        ctx.shape.resolution_m,
    );
    detect_basins(
        &ctx.coarse,
        &ctx.valid,
        ctx.shape,
        &ctx.hydro,
        units,
        geom,
        &ctx.pyramid,
        &fused.q_fused,
        &slope_stub,
        &BasinConfig { tendency: BasinTendency::Standard, min_area_m2: min_area },
    )
    .unwrap()
}
