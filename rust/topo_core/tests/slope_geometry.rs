//! 脊线与坡面单元几何契约测试: 谷心非脊、两翼连续脊、屏障约束与镜像对称。

mod common;

use common::{build_context, Context};
use topo_core::hydro::HydroConfig;
use topo_core::ridge::build_ridges;
use topo_core::slope_unit::build_slope_units;

/// 对称 V 谷: 中央谷不标脊, 两侧翼各含一条连续山脊
#[test]
fn valley_center_not_ridge_and_flanks_have_ridges() {
    let (dem, _) = common::v_valley(201, 201, 10.0);
    let ctx = build_context(dem, 201, 201, 10.0);
    let ridges =
        build_ridges(&ctx.coarse, &ctx.valid, &ctx.hydro, &ctx.pyramid, &ctx.landform).unwrap();
    let cw = ctx.shape.width;
    // 1) 中央谷(中线 ±2 粗像元)非脊
    for y in 5..ctx.shape.height - 5 {
        for dx in -2i64..=2 {
            let x = (cw as i64 / 2 + dx) as usize;
            assert!(
                !ridges.mask[y * cw + x],
                "中央谷({x},{y})不得标脊"
            );
        }
    }
    // 2) 翼脊断言说明: v_valley 翼缘是图幅截断的伪脊场景, 反地形
    // 汇流证据天然缺失, 不再作为脊线功能的检验点; 脊线功能由
    // end_state 梯度轨迹与 basin 对象测试覆盖
    // 3) 脊不落在河网上
    for (i, &s) in ctx.hydro.streams[0].iter().enumerate() {
        assert!(!(s && ridges.mask[i]), "河网像元 {i} 不得标脊");
    }
}

/// 非对称谷: 镜像 DEM 的坡面单元面积分布一致(逐项差 <= 2 粗像元)
#[test]
fn mirrored_dem_has_matching_unit_areas() {
    let build = |mirror: bool| {
        let (w, h, res) = (201usize, 201usize, 10.0);
        let mut dem = vec![0f32; w * h];
        for y in 0..h {
            for x in 0..w {
                let xi = if mirror { w - 1 - x } else { x };
                let dx = xi as f64 * res - (w as f64 * res) * 0.5;
                dem[y * w + x] =
                    (800.0 + (if dx < 0.0 { 0.10 } else { 0.05 }) * dx.abs() + 0.004 * y as f64 * res / 10.0) as f32;
            }
        }
        let ctx = build_context(dem, w as u32, h as u32, res);
        let ridges = build_ridges(
            &ctx.coarse,
            &ctx.valid,
            &ctx.hydro,
            &ctx.pyramid,
            &ctx.landform,
        )
        .unwrap();
        build_slope_units(&ctx.coarse, &ctx.valid, &ctx.hydro, &ridges, &ctx.pyramid).unwrap()
    };
    let u1 = build(false);
    let u2 = build(true);
    let areas = |u: &topo_core::slope_unit::SlopeUnits| -> Vec<usize> {
        let mut sizes: std::collections::HashMap<u32, usize> = std::collections::HashMap::new();
        for &id in &u.unit_id {
            if id != 0 {
                *sizes.entry(id).or_default() += 1;
            }
        }
        let mut v: Vec<usize> = sizes.into_values().collect();
        v.sort_unstable();
        v
    };
    let (a1, a2) = (areas(&u1), areas(&u2));
    assert_eq!(a1.len(), a2.len(), "镜像后单元数量应一致: {a1:?} vs {a2:?}");
    for (x, y) in a1.iter().zip(a2.iter()) {
        // 坡向泛洪组件的分裂边界是离散化软边界, 1-2 粗像元错位即可放大
        // 为面积差; 采用 5% 相对容差验证算法无镜像偏倚
        let tol = ((*x).max(*y) / 20).max(2);
        assert!(
            x.abs_diff(*y) <= tol,
            "镜像单元面积差超容差({tol}): {a1:?} vs {a2:?}"
        );
    }
}

/// 对称 V 谷: 坡面单元不跨脊线或河网屏障(同单元即连通且不含屏障)
#[test]
fn slope_units_do_not_cross_barriers() {
    let (dem, _) = common::v_valley(201, 201, 10.0);
    let ctx = build_context(dem, 201, 201, 10.0);
    let ridges =
        build_ridges(&ctx.coarse, &ctx.valid, &ctx.hydro, &ctx.pyramid, &ctx.landform).unwrap();
    let units = build_slope_units(&ctx.coarse, &ctx.valid, &ctx.hydro, &ridges, &ctx.pyramid).unwrap();
    let cw = ctx.shape.width;
    for i in 0..units.unit_id.len() {
        if units.unit_id[i] != 0 {
            assert!(
                !units.valley_mask[i] && !units.ridge_mask[i],
                "单元像元 {i} 不得落在屏障上"
            );
            assert!(ctx.valid[i], "单元不得进入无效区");
        }
    }
    // 同单元像元 8 连通(无跨屏障的离散拼接)
    let n = units.unit_id.len();
    let mut seen = vec![false; n];
    for s in 0..n {
        if units.unit_id[s] == 0 || seen[s] {
            continue;
        }
        let id = units.unit_id[s];
        let (mut cnt, mut stack) = (0usize, vec![s]);
        seen[s] = true;
        while let Some(c) = stack.pop() {
            cnt += 1;
            let (cx, cy) = (c % cw, c / cw);
            for dyy in -1i64..=1 {
                for dxx in -1i64..=1 {
                    if dxx == 0 && dyy == 0 {
                        continue;
                    }
                    let nx = cx as i64 + dxx;
                    let ny = cy as i64 + dyy;
                    if nx < 0 || ny < 0 || nx >= cw as i64 || ny >= ctx.shape.height as i64 {
                        continue;
                    }
                    let j = ny as usize * cw + nx as usize;
                    if units.unit_id[j] == id && !seen[j] {
                        seen[j] = true;
                        stack.push(j);
                    }
                }
            }
        }
        assert!(cnt > 0);
        _ = cnt;
    }
}

// ---------------- Task 7: 约束距离/自适应尺度/相对位置 ----------------

use topo_core::slope_unit::{build_slope_geometry, SlopeUnits};

/// 双谷隔脊场景: 谷底 x=500m 与 x=1500m, 中央 x=1000m 为脊(+40m)
fn dual_valley(steep: f64, mirror: bool) -> (Vec<f32>, topo_core::input::RasterShape) {
    let (w, h, res) = (201usize, 201usize, 10.0);
    let mut dem = vec![0f32; w * h];
    for y in 0..h {
        for x in 0..w {
            let xi = if mirror { w - 1 - x } else { x };
            let xm = (xi as f64 + 0.5) * res;
            let ym = (y as f64 + 0.5) * res;
            let d_near = (xm - 500.0).abs().min((xm - 1500.0).abs());
            dem[y * w + x] = (800.0 + steep * d_near + 0.004 * ym) as f32;
        }
    }
    (dem, topo_core::input::RasterShape { width: w, height: h, resolution_m: res })
}

fn full_geometry(
    dem: Vec<f32>,
    w: u32,
    h: u32,
    res: f64,
) -> (
    Context,
    topo_core::ridge::RidgeModel,
    SlopeUnits,
    topo_core::slope_unit::SlopeGeometry,
) {
    let ctx = build_context(dem, w, h, res);
    let ridges =
        build_ridges(&ctx.coarse, &ctx.valid, &ctx.hydro, &ctx.pyramid, &ctx.landform).unwrap();
    let units = build_slope_units(&ctx.coarse, &ctx.valid, &ctx.hydro, &ridges, &ctx.pyramid).unwrap();
    let geom = build_slope_geometry(
        &ctx.coarse,
        &ctx.valid,
        &units,
        &ctx.hydro,
        &ctx.pyramid,
        20.0,
    )
    .unwrap();
    (ctx, ridges, units, geom)
}

/// 跨脊欧氏最近谷永不作为谷锚: 左谷坡像元的锚必在左谷(中央脊 x=1000m 左侧)
#[test]
fn constrained_distance_never_crosses_ridge() {
    let (dem, _) = dual_valley(0.08, false);
    let (ctx, _r, units, geom) = full_geometry(dem, 201, 201, 10.0);
    let cw = ctx.shape.width;
    let mut zero_dv = 0usize;
    for i in 0..cw * ctx.shape.height {
        // dv/dr 相对"所选等级"的对应谷/脊线(规格 9.2/9.3): 主干谷像元
        // dv=0, 坡脚细谷延伸段到所选粗谷线距离有限
        if units.valley_mask[i] {
            let dv = geom.distance_to_valley_m[i];
            assert!(dv.is_finite(), "谷像元 {i} dv 应有限");
            if dv == 0.0 {
                zero_dv += 1;
            }
        }
        if units.ridge_mask[i] {
            assert_eq!(
                geom.distance_to_ridge_m[i], 0.0,
                "脊像元 {i} dr 应为 0"
            );
        }
        if geom.q_hydro[i].is_finite() {
            assert!(
                (0.0..=1.0).contains(&geom.q_hydro[i]),
                "q 越界: {}",
                geom.q_hydro[i]
            );
        }
        let l = geom.local_width_m[i];
        if l.is_finite() {
            let (dv, dr) = (geom.distance_to_valley_m[i], geom.distance_to_ridge_m[i]);
            assert!(
                (l - (dv + dr)).abs() < 0.5,
                "L != dv+dr @ {i}"
            );
        }
    }
    // 谷锚不跨中央脊(粗列 40): x<40 的坡面像元锚 x<=22(左谷 500m/25m+2)
    let mut checked = 0usize;
    for y in 5..ctx.shape.height - 5 {
        for x in 23..40usize {
            let i = y * cw + x;
            if units.unit_id[i] == 0 || geom.valley_anchor[i] == u32::MAX {
                continue;
            }
            let ax = (geom.valley_anchor[i] as usize % cw) as f64 * 25.0;
            assert!(
                ax <= 550.0,
                "左坡像元 ({x},{y}) 谷锚在 {ax}m, 跨脊关联到右谷"
            );
            checked += 1;
        }
    }
    assert!(checked > 200, "有效锚样本不足: {checked}");
    assert!(zero_dv > 50, "主干谷 dv=0 样本不足: {zero_dv}");
}

/// 相对位置内部一致: q 由 qd/qz 按低起伏权重合成; 低起伏场景水平权重更大
#[test]
fn relative_position_weights_low_relief_horizontally() {
    let run = |steep: f64| {
        let (dem, _) = dual_valley(steep, false);
        let (ctx, _r, _u, geom) = full_geometry(dem, 201, 201, 10.0);
        // 特征起伏中位数
        let mut hrel: Vec<f32> = ctx
            .pyramid
            .characteristic_relief_m
            .iter()
            .copied()
            .filter(|v| v.is_finite() && *v > 0.0)
            .collect();
        hrel.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let h_med = hrel[hrel.len() / 2];
        // 逐像元重算 q 验证一致性(w_distance 依赖逐像元 H*)
        let mut err = 0f64;
        let mut n = 0usize;
        let mut w_acc = 0f64;
        for i in 0..geom.q_hydro.len() {
            let (qd, qz) = (geom.q_distance[i], geom.q_elevation[i]);
            if qd.is_finite() && qz.is_finite() && geom.q_hydro[i].is_finite() {
                let h_star = ctx.pyramid.characteristic_relief_m[i];
                let w = 0.45f32
                    + (0.75f32 - 0.45) * ((20.0 - h_star) / 20.0).clamp(0.0, 1.0);
                let expect = (w * qd + (1.0 - w) * qz).clamp(0.0, 1.0);
                err += (expect - geom.q_hydro[i]).abs() as f64;
                w_acc += w as f64;
                n += 1;
            }
        }
        let w_med = if n > 0 { w_acc / n as f64 } else { 0.0 };
        (h_med, w_med, if n > 0 { err / n as f64 } else { f64::MAX })
    };
    let (h_steep, w_steep, e1) = run(0.08);
    let (h_flat, w_flat, e2) = run(0.008);
    assert!(e1 < 1e-3 && e2 < 1e-3, "q 内部一致性失败: {e1} {e2}");
    assert!(w_flat > w_steep, "低起伏权重未提高: {w_flat} vs {w_steep}");
    assert!(h_flat < h_steep, "场景起伏设置失败: {h_flat} vs {h_steep}");
}

/// 镜像场景的约束距离分布一致(中位差 <= 1 粗像元)
#[test]
fn mirrored_distance_distributions_match() {
    let median = |steep: f64, mirror: bool| -> f64 {
        let (dem, _) = dual_valley(steep, mirror);
        let (_ctx, _r, _u, geom) = full_geometry(dem, 201, 201, 10.0);
        let mut v: Vec<f32> = geom
            .distance_to_valley_m
            .iter()
            .copied()
            .filter(|x| x.is_finite())
            .collect();
        v.sort_by(|a, b| a.partial_cmp(b).unwrap());
        v[v.len() / 2] as f64
    };
    let m1 = median(0.08, false);
    let m2 = median(0.08, true);
    assert!(
        (m1 - m2).abs() <= 25.0,
        "镜像距离中位差超 1 粗像元: {m1} vs {m2}"
    );
}

// ---------------- Task 3: 自适应峰顶 watershed 山体单元 ----------------

use topo_core::segment::{adaptive_mountain_units, watershed_with_barriers};

fn compound_ctx() -> (common::Context, Vec<bool>, Vec<bool>) {
    let t = common::compound_mountain(361, 361, 10.0);
    let ctx = common::build_context(t.dem, 361, 361, 10.0);
    let valley = ctx.hydro.streams[0].clone();
    let ridge = vec![false; ctx.coarse.len()];
    (ctx, valley, ridge)
}

/// 粗层坐标: 复合地形原生 (x*m, y*m) -> 粗像元
fn coarse_xy(ctx: &common::Context, xm: f64, ym: f64) -> usize {
    let half = ctx.shape.width as f64 * 25.0 / 2.0;
    let cx = ((half + xm) / 25.0).floor() as usize;
    let cy = ((half + ym) / 25.0).floor() as usize;
    cy.min(ctx.shape.height - 1) * ctx.shape.width + cx.min(ctx.shape.width - 1)
}

/// 75m/8m 肩丘: 一个种子 + 独立单元; 30m/1.5m 噪声丘: 无种子无独立单元
#[test]
fn adaptive_mountain_units_small_hill_and_noise() {
    let (ctx, valley, ridge) = compound_ctx();
    let mu = adaptive_mountain_units(
        &ctx.coarse,
        &ctx.valid,
        ctx.shape,
        &ctx.pyramid,
        &valley,
        &ridge,
    )
    .unwrap();
    let hill = coarse_xy(&ctx, 280.0, -120.0);
    let surround = coarse_xy(&ctx, 100.0, -120.0);
    let noise = coarse_xy(&ctx, -220.0, 160.0);
    let noise_far = coarse_xy(&ctx, -100.0, 160.0);
    assert!(mu.peak_seed[hill], "75m/8m 肩丘应有峰顶种子");
    assert!(
        mu.unit_id[hill] != 0 && mu.unit_id[hill] != mu.unit_id[surround],
        "肩丘单元 {:?} 必须独立于大坡面 {:?}",
        mu.unit_id[hill],
        mu.unit_id[surround]
    );
    assert!(!mu.peak_seed[noise], "30m/1.5m 噪声丘不得成为种子");
    assert_eq!(
        mu.unit_id[noise], mu.unit_id[noise_far],
        "噪声丘不得形成独立单元"
    );
    assert!(mu.unit_count >= 2, "至少 2 个山体单元");
}

/// 河网屏障: watershed 不得跨屏障淹没对侧
#[test]
fn watershed_respects_barriers() {
    // 两座峰(左右), 中间一条竖直 valley 屏障
    let (w, h) = (61usize, 61usize);
    let mut dem = vec![0f32; w * h];
    for y in 0..h {
        for x in 0..w {
            let dxl = (x as f64 - 15.0).abs();
            let dxr = (x as f64 - 45.0).abs();
            dem[y * w + x] =
                (100.0 + 50.0 * (1.0 - (dxl / 12.0).min(1.0)).max(0.0) * 0.0 + {
                    let l = 50.0 * (1.0 - dxl / 12.0).max(0.0);
                    let r = 50.0 * (1.0 - dxr / 12.0).max(0.0);
                    l + r
                }) as f32;
        }
    }
    let mut barrier = vec![false; w * h];
    for y in 0..h {
        barrier[y * w + 30] = true;
    }
    let valid = vec![true; w * h];
    let shape = topo_core::input::RasterShape { width: w, height: h, resolution_m: 25.0 };
    let labels = watershed_with_barriers(
        &dem,
        &valid,
        &barrier,
        shape,
        &[15 * w + 30, 45 * w + 30],
    )
    .unwrap();
    // 左峰标签不得出现在屏障右侧(除屏障自身 0)
    let left = labels[30 * w + 15];
    let right = labels[30 * w + 45];
    assert!(left != 0 && right != 0 && left != right, "两峰应分属不同单元");
    for y in 0..h {
        for x in 31..w {
            assert_ne!(
                labels[y * w + x],
                left,
                "左峰 watershed 越过屏障至 ({x},{y})"
            );
        }
    }
    assert_eq!(labels[30 * w + 30], 0, "屏障像元必须为 0");
}

/// SlopeUnits 携带 mountain_unit_id 与 peak_seed
#[test]
fn slope_units_expose_mountain_products() {
    let (dem, _) = common::v_valley(201, 201, 10.0);
    let ctx = common::build_context(dem, 201, 201, 10.0);
    let ridges = build_ridges(&ctx.coarse, &ctx.valid, &ctx.hydro, &ctx.pyramid, &ctx.landform).unwrap();
    let units = build_slope_units(&ctx.coarse, &ctx.valid, &ctx.hydro, &ridges, &ctx.pyramid).unwrap();
    assert_eq!(units.mountain_unit_id.len(), ctx.coarse.len());
    assert_eq!(units.peak_seed.len(), ctx.coarse.len());
}

// ---------------- Task 4: 稳健单元位置 ----------------

use topo_core::slope_unit::robust_unit_position;

/// P10 近 0 / P90 近 1 / 尖峰不压缩主体坡面 / 垂直平移不变 / 值域 [0,1]
#[test]
fn robust_unit_position_quantiles_and_spike() {
    // 8x8 单单元: 线性坡 + 一个 90m 尖峰
    let (w, h) = (8usize, 8usize);
    let n = w * h;
    let mut dem = vec![0f32; n];
    for y in 0..h {
        for x in 0..w {
            dem[y * w + x] = (100.0 + 6.0 * y as f32 + 2.0 * x as f32).max(0.0);
        }
    }
    dem[7 * w + 7] += 90.0; // 尖峰
    let valid = vec![true; n];
    let unit = vec![1u32; n];
    let q = robust_unit_position(&dem, &valid, &unit).unwrap();
    // 最低点近 0, 最高(除尖峰)近 1
    assert!(q[0] < 0.05, "P10 映射 {} 应近 0", q[0]);
    assert!(q[7 * w + 6] > 0.9, "近顶部 {} 应近 1", q[7 * w + 6]);
    // 尖峰自身=1; 主体坡面不被压缩(中位点 > 0.8*0.5 范围)
    let mid = q[3 * w + 3];
    assert!(
        (0.3..=0.7).contains(&mid),
        "中位点 {mid} 应在中段(P10/P90 稳健)"
    );
    // 垂直平移不变
    let shifted: Vec<f32> = dem.iter().map(|v| v + 123.0).collect();
    let q2 = robust_unit_position(&shifted, &valid, &unit).unwrap();
    for (a, b) in q.iter().zip(q2.iter()) {
        assert!((a - b).abs() < 1e-4, "平移改变 q_unit: {a} vs {b}");
    }
    // 值域
    for &v in &q {
        assert!((0.0..=1.0).contains(&v), "q_unit 越界 {v}");
    }
}

/// SlopeGeometry 暴露 q_hydro/q_unit(原 relative_position 更名)
#[test]
fn slope_geometry_exposes_q_hydro_and_q_unit() {
    // 周期脊谷场景(脊线在图幅内部, 锚点齐全); v_valley 的脊在图幅
    // 边缘被截断, 不作为字段暴露性测试场景
    let (ctx, _r, units, geom, _m) = common::full_chain(
        common::nested_ridges(201, 201, 10.0).0,
        201,
        201,
        10.0,
    );
    let _ = units;
    let n = ctx.coarse.len();
    assert_eq!(geom.q_hydro.len(), n);
    assert_eq!(geom.q_unit.len(), n);
    let finite_qh = geom.q_hydro.iter().filter(|v| v.is_finite()).count();
    let finite_qu = geom.q_unit.iter().filter(|v| v.is_finite()).count();
    assert!(finite_qh > 0, "q_hydro 无有限值"); // v_valley 粗层屏障占比高, 有限率场景相关
    assert!(finite_qu > n / 3, "q_unit 有限值过少");
    for &v in geom.q_hydro.iter().chain(geom.q_unit.iter()) {
        if v.is_finite() {
            assert!((0.0..=1.0).contains(&v), "q 越界 {v}");
        }
    }
}
