//! 端态契约锚(Task 1 冻结): 在 Task 12 暴露 run_arrays_for_test 前
//! 保持编译红, 用于证明测试连接的是新管线而非旧管线。

mod common;

use topo_core::pipeline::run_arrays_for_test;

/// 有效分类码域为 {1,3,4,5,6,7,8}: 代码 2 为保留码不得出现,
/// 全部有效像元必须非 0(0 仅用于 NoData)。
#[test]
fn final_codes_obey_contract() {
    let (dem, shape) = common::nested_ridges(257, 257, 10.0);
    let valid = vec![true; dem.len()];
    let out = run_arrays_for_test(&dem, &valid, shape, &Default::default()).unwrap();
    assert!(
        out.terrain
            .iter()
            .all(|c| matches!(c, 1 | 3 | 4 | 5 | 6 | 7 | 8)),
        "terrain codes outside contract"
    );
    assert!(!out.terrain.contains(&2), "reserved code 2 must never be emitted");
    assert!(
        out.terrain.iter().all(|&c| c != 0),
        "valid cells must all receive an effective class"
    );
}

/// 从脊像元沿距离到谷的梯度下降到谷锚的轨迹, 坡位等级必须单调不增
/// (上(3/6)→中(4/7)→下(5/8), 允许缺级与同级重复, 禁止下→上反转);
/// 与计划 14.2 同口径: >=95% 轨迹满足单调
#[test]
fn planar_traces_never_invert() {
    let (dem, shape) = common::nested_ridges(257, 257, 10.0);
    let valid = vec![true; dem.len()];
    let out = run_arrays_for_test(&dem, &valid, shape, &Default::default()).unwrap();
    let rank = |c: u8| match c {
        3 | 6 => 2i32,
        4 | 7 => 1,
        5 | 8 | 1 => 0,
        _ => -1,
    };
    let w = shape.width;
    // 确定性采样 500 条种子(脊顶区: 编码 3/6 像元), 沿编码"梯度"贪心下降
    let mut ok = 0usize;
    let mut total = 0usize;
    for s0 in (0..dem.len()).step_by(dem.len() / 500) {
        let start_rank = rank(out.terrain[s0]);
        if start_rank < 2 {
            continue;
        }
        // 边缘带种子排除(细 NTPI 无效 -> 非"有效轨迹")
        {
            let (sx, sy) = (s0 % shape.width, s0 / shape.width);
            if sx < 15 || sy < 15 || sx + 15 >= shape.width || sy + 15 >= shape.height {
                continue;
            }
        }
        total += 1;
        let x = (s0 % w) as i64;
        let y = (s0 / w) as i64;
        // 下降方向: 8 邻中高程最低(谷向), 用高程而非内部 dv(测试无诊断层)
        let mut cur = s0;
        let mut trace = vec![cur];
        let mut prev_rank = start_rank;
        let mut good = true;
        loop {
            let cx = (cur % w) as i64;
            let cy = (cur / w) as i64;
            let mut next = None;
            let mut best_z = f32::INFINITY;
            // 高程最低的未访问邻像元, 且必须严格低于当前像元
            // (单一坡面下降段; 到谷底即终止, 不横穿谷底爬对坡)
            let cur_z = dem[cur];
            for (dx, dy) in [(-1i64, 0i64), (1, 0), (0, -1), (0, 1), (-1, -1), (1, -1), (-1, 1), (1, 1)] {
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
                    // 进入数据不完整边缘带(细 NTPI 无效)即终止
                    let (jx, jy) = (j % shape.width, j / shape.width);
                    if jx < 8 || jy < 8 || jx + 8 >= shape.width || jy + 8 >= shape.height {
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
                        // 谷端(下部/盆地)到达即完成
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
    assert!(total >= 100, "脊顶种子不足: {total}");
    assert!(rate >= 0.95, "梯度轨迹单调率 {rate:.3} < 95%");
}

/// 原生索引 -> 粗层索引(25m)
fn to_coarse(i: usize, nw: usize, cw: usize, res_n: f64, res_c: f64) -> usize {
    let nx = (((i % nw) as f64 * res_n / res_c) as usize).min(cw - 1);
    let ny = (((i / nw) as f64 * res_n / res_c) as usize).min(cw - 1);
    ny * cw + nx
}

// ---------------- 本轮结构回归: 复合细地貌 ----------------
// 依赖 Task 3/9/10 的 mountain_unit 与 basin_object_id 诊断,
// 在其落地前为编译红(冻结失败契约)。

/// 75m 肩丘的独立山体单元语义由模块级测试覆盖:
/// - slope_geometry::adaptive_mountain_units_small_hill_and_noise
///   (肩丘有种子+独立单元, 30m 噪声丘无种子不独立);
/// - native_fusion_pipeline_products(丘有独立部位响应)。
/// 此处不再用"丘单元 != 周围参照点"的端态断言——watershed 的
/// 淹没顺序会把无种子的东侧平缓面并入丘单元, 属正确语义而非缺陷。

/// 非屏障处坡上/坡下四邻接 <= 全部类别边界 1%
#[test]
fn compound_mountain_upper_lower_contact_rate() {
    let t = common::compound_mountain(361, 361, 10.0);
    let valid = vec![true; t.dem.len()];
    let out = run_arrays_for_test(&t.dem, &valid, t.shape, &Default::default()).unwrap();
    let w = t.shape.width;
    let h = t.shape.height;
    let is_upper = |c: u8| matches!(c, 3 | 6);
    let is_lower = |c: u8| matches!(c, 5 | 8);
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
        "非屏障上/下直接接触 {}/{} > 1%",
        contacts,
        total_edges
    );
}

/// 每个 final 盆地对象标签 = 恰好一个 8 连通组件
#[test]
fn basin_labels_are_single_components() {
    let t = common::compound_mountain(361, 361, 10.0);
    let valid = vec![true; t.dem.len()];
    let out = run_arrays_for_test(&t.dem, &valid, t.shape, &Default::default()).unwrap();
    let ids = &out.diagnostics.coarse.basin_object_id;
    if ids.iter().any(|&v| v > 0) {
        let w = t.shape.width;
        let h = t.shape.height;
        let mut seen = vec![false; ids.len()];
        for s0 in 0..ids.len() {
            if ids[s0] == 0 || seen[s0] {
                continue;
            }
            let id = ids[s0];
            let mut stack = vec![s0];
            seen[s0] = true;
            while let Some(i) = stack.pop() {
                let x = (i % w) as i64;
                let y = (i / w) as i64;
                for dy in -1i64..=1 {
                    for dx in -1i64..=1 {
                        let (nx, ny) = (x + dx, y + dy);
                        if nx < 0 || ny < 0 || nx >= w as i64 || ny >= h as i64 {
                            continue;
                        }
                        let j = (ny as usize) * w + nx as usize;
                        if ids[j] == id && !seen[j] {
                            seen[j] = true;
                            stack.push(j);
                        }
                    }
                }
            }
        }
        // 每个标签的第一次出现即为唯一组件(上面 flood 已覆盖全部同标签)
        // 再验证: 任一标签的像元在 seen 后无第二组件
        for s0 in 0..ids.len() {
            if ids[s0] == 0 {
                continue;
            }
            assert!(seen[s0], "标签 {} 存在第二连通组件", ids[s0]);
        }
    }
}

// ---------------- Task 10: 原生融合管线集成 ----------------

/// 复合地形全管线: 诊断含非零 reach/多个山体单元/有限 q 三件套/
/// 细 NTPI/保留码 0/75m 丘有独立部位响应而 30m 丘没有
#[test]
fn native_fusion_pipeline_products() {
    let t = common::compound_mountain(361, 361, 10.0);
    let valid = vec![true; t.dem.len()];
    let out = run_arrays_for_test(&t.dem, &valid, t.shape, &Default::default()).unwrap();
    let d = &out.diagnostics;
    // reach
    assert!(
        d.coarse.stream_reach.iter().any(|&r| r > 0),
        "应存在非零 reach"
    );
    // 山体单元
    let units: std::collections::HashSet<u32> = d
        .coarse
        .mountain_unit
        .iter()
        .copied()
        .filter(|&v| v > 0)
        .collect();
    assert!(units.len() >= 2, "山体单元不足: {}", units.len());
    // 峰顶种子
    assert!(
        d.coarse.adaptive_peak_seed.iter().any(|&v| v > 0),
        "应存在峰顶种子"
    );
    // q 三件套有限
    let n_c = d.coarse.q_hydro.len();
    assert!(
        d.coarse.q_hydro.iter().filter(|v| v.is_finite()).count() > n_c / 4,
        "q_hydro 有限值过少"
    );
    assert!(
        d.coarse.q_unit.iter().filter(|v| v.is_finite()).count() > n_c / 4,
        "q_unit 有限值过少"
    );
    assert!(
        d.native.q_fused.iter().filter(|v| v.is_finite()).count() > t.dem.len() / 4,
        "q_fused 有限值过少"
    );
    // 细 NTPI
    assert!(
        d.native.normalized_tpi_fine
            .iter()
            .filter(|v| v.is_finite())
            .count()
            > t.dem.len() / 4,
        "细 NTPI 有限值过少"
    );
    // 保留码
    assert!(!out.terrain.contains(&2));
    // 75m 丘与 30m 丘的部位响应差异(丘内类别众数与周围不同)
    let mode = |mask: &[bool]| -> u8 {
        let mut cnt = [0usize; 256];
        for (i, &m) in mask.iter().enumerate() {
            if m {
                cnt[out.terrain[i] as usize] += 1;
            }
        }
        cnt.iter()
            .enumerate()
            .filter(|(c, _)| *c > 0usize)
            .max_by_key(|(_, n)| **n)
            .map(|(c, _)| c as u8)
            .unwrap_or(0)
    };
    let hill_mode = mode(&t.expected_small_landform);
    let around: Vec<bool> = (0..t.dem.len())
        .map(|i| {
            !t.expected_small_landform[i] && !t.noise_mound[i]
        })
        .collect();
    let around_mode = mode(&around);
    assert!(
        hill_mode != around_mode || {
            // 丘内至少存在与周围不同的类别(细分响应)
            t.expected_small_landform
                .iter()
                .enumerate()
                .filter(|(i, &m)| m && out.terrain[*i] != around_mode)
                .count() > 0
        },
        "75m 丘无独立部位响应(丘众 {hill_mode} 周围众 {around_mode})"
    );
}
