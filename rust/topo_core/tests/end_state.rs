//! 端态契约测试（Proto-B v2 西南区 8 类地形部位）。

mod common;

use topo_core::pipeline::run_arrays_for_test;

/// 有效分类码域为 {1..=8}；有效像元零丢失（0 仅用于 NoData）。
#[test]
fn final_codes_obey_contract() {
    let (dem, shape) = common::nested_ridges(257, 257, 10.0);
    let valid = vec![true; dem.len()];
    let out = run_arrays_for_test(&dem, &valid, shape, &Default::default()).unwrap();
    assert!(
        out.terrain.iter().all(|&c| (1..=8).contains(&c)),
        "terrain codes outside 1..=8 contract"
    );
    assert_eq!(
        out.terrain.iter().filter(|&&c| c != 0).count(),
        valid.len(),
        "valid cells must all receive an effective class"
    );
}

/// 嵌套山脊沿最陡下降轨迹从坡上(5/8)到坡下(3/6)的单调率 >= 95%。
#[test]
fn planar_traces_never_invert() {
    let (dem, shape) = common::nested_ridges(257, 257, 10.0);
    let valid = vec![true; dem.len()];
    let out = run_arrays_for_test(&dem, &valid, shape, &Default::default()).unwrap();
    let rank = |c: u8| match c {
        5 | 8 => 2i32, // 上
        4 | 7 => 1,    // 中
        3 | 6 | 1 | 2 => 0, // 下/盆地
        _ => -1,
    };
    let w = shape.width;
    let mut ok = 0usize;
    let mut total = 0usize;
    for s0 in (0..dem.len()).step_by((dem.len() / 500).max(1)) {
        let start_rank = rank(out.terrain[s0]);
        if start_rank < 2 {
            continue;
        }
        let (sx, sy) = (s0 % w, s0 / w);
        if sx < 15 || sy < 15 || sx + 15 >= w || sy + 15 >= shape.height {
            continue;
        }
        total += 1;
        let mut cur = s0;
        let mut trace = vec![cur];
        let mut prev_rank = start_rank;
        let mut good = true;
        loop {
            let cx = (cur % w) as i64;
            let cy = (cur / w) as i64;
            let cur_z = dem[cur];
            let mut next = None;
            let mut best_z = f32::INFINITY;
            for (dx, dy) in [
                (-1i64, 0i64), (1, 0), (0, -1), (0, 1),
                (-1, -1), (1, -1), (-1, 1), (1, 1),
            ] {
                let nx = cx + dx;
                let ny = cy + dy;
                if nx < 0 || ny < 0 || nx >= w as i64 || ny >= shape.height as i64 {
                    continue;
                }
                let j = (ny as usize) * w + nx as usize;
                if trace.contains(&j) || dem[j] >= cur_z {
                    continue;
                }
                if dem[j] < best_z {
                    best_z = dem[j];
                    next = Some(j);
                }
            }
            match next {
                Some(j) => {
                    let (jx, jy) = (j % w, j / w);
                    if jx < 8 || jy < 8 || jx + 8 >= w || jy + 8 >= shape.height {
                        break;
                    }
                    trace.push(j);
                    cur = j;
                    let r = rank(out.terrain[j]);
                    if r >= 0 {
                        if r > prev_rank {
                            good = false;
                            break;
                        }
                        prev_rank = r;
                        if r == 0 {
                            break;
                        }
                    }
                }
                None => break,
            }
            if trace.len() >= 120 {
                break;
            }
        }
        if good {
            ok += 1;
        }
    }
    let rate = if total > 0 { ok as f64 / total as f64 } else { 0.0 };
    assert!(total >= 20, "脊顶种子不足: {total}");
    assert!(rate >= 0.95, "梯度轨迹单调率 {rate:.3} < 95%");
}

/// 复合山地场景非屏障处坡上(5/8)与坡下(3/6)直接四邻接占比 <= 1%。
#[test]
fn compound_mountain_upper_lower_contact_rate() {
    let t = common::compound_mountain(361, 361, 10.0);
    let valid = vec![true; t.dem.len()];
    let out = run_arrays_for_test(&t.dem, &valid, t.shape, &Default::default()).unwrap();
    let w = t.shape.width;
    let h = t.shape.height;
    let is_upper = |c: u8| matches!(c, 5 | 8);
    let is_lower = |c: u8| matches!(c, 3 | 6);
    let mut contacts = 0usize;
    let mut total_edges = 0usize;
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
        "非屏障上/下直接接触 {contacts}/{total_edges} > 1%"
    );
}

/// Proto-B v2 管线输出完整的物理诊断场与统计报告。
#[test]
fn proto_b_v2_pipeline_products() {
    let t = common::compound_mountain(361, 361, 10.0);
    let valid = vec![true; t.dem.len()];
    let out = run_arrays_for_test(&t.dem, &valid, t.shape, &Default::default()).unwrap();
    let d = &out.diagnostics;
    assert_eq!(d.h_rel.len(), out.work_shape.width * out.work_shape.height);
    assert!(d.h_rel.iter().all(|v| v.is_finite() && (0.0..=1.0).contains(v)));
    assert!(d.z_macro.iter().all(|v| v.is_finite()));
    assert!(d.rel_macro.iter().all(|v| v.is_finite() && *v >= 0.0));
    assert!(d.tpi300.iter().all(|v| v.is_finite()));
    assert!(d.tpi1800.iter().all(|v| v.is_finite()));
    assert!(d.slope_smooth.iter().all(|v| v.is_finite() && *v >= 0.0));
    assert_eq!(out.raster_report.total_valid_px, valid.len());
    assert_eq!(out.raster_report.by_class.len(), 8);
}
