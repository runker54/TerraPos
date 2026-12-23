//! Proto-B v2 西南区 8 类地形部位专项回归测试。
//!
//! 覆盖：
//! 1. 精确 8 类名称、隶属度与调色板；
//! 2. 500 m 丘山官方分界（高海拔 0% 丘陵、低海拔 0% 盆地/山地且低平归 3、<500 m 深切峡谷归山地且无盆地）；
//! 3. 山地对象级盆地提取（10 ha / 150 m、自适应外环 R_ring > 600 m、16 方位 >= 10/16 拦截单侧 NoData 与边缘截断、高台平顶拒收、山间/宽谷正交分离）；
//! 4. HC-05 高凸山顶缓台护栏（栅格级与图斑级严禁误入盆地 1/2 或坡下 3/6）；
//! 5. Level-3 图斑核环精判（slp_core <= 8.5° 坡度守卫 + 最小期望隶属度风险判别）；
//! 6. 同坡面单调性（下 < 中 < 上）；
//! 7. NoData 保留、5 m work_factor > 1 孤立有效像元零丢失、确定性及写前输入碰撞保护。

use topo_core::input::RasterShape;
use topo_core::pipeline::{assert_outputs_not_colliding_dem, run_arrays_for_test, Params};
use topo_core::proto_b_v2::{
    classify_parcel_features, compute_proto_b_v2_grid, extract_mountain_basins,
    min_expected_risk_choice, ParcelFeatures, ProtoBParams, CLASS_NAMES, COLORMAP_RGB,
    MEMBERSHIP_F,
};

#[test]
fn exact_8_class_enum_membership_and_palette() {
    let expected_names = [
        (1u8, "山间盆地"),
        (2, "宽谷盆地"),
        (3, "丘陵下部"),
        (4, "丘陵中部"),
        (5, "丘陵上部"),
        (6, "山地坡下"),
        (7, "山地坡中"),
        (8, "山地坡上"),
    ];
    assert_eq!(CLASS_NAMES, expected_names);
    let expected_f = [0.0, 0.86, 0.95, 0.84, 0.77, 0.62, 0.75, 0.65, 0.47];
    for i in 1..=8 {
        assert!((MEMBERSHIP_F[i] - expected_f[i]).abs() < 1e-12);
    }
    assert_eq!(COLORMAP_RGB[0], [0, 0, 0]);
    assert_eq!(COLORMAP_RGB[1], [27, 158, 119]);
    assert_eq!(COLORMAP_RGB[2], [56, 168, 224]);
    assert_eq!(COLORMAP_RGB[8], [215, 48, 39]);
}

#[test]
fn official_500m_boundary_and_canyon_rule() {
    let params = ProtoBParams::default();
    let h = 100usize;
    let w = 100usize;
    let valid = vec![true; h * w];

    // 1) 高海拔山地（700–1500 m）→ 严格 0% 丘陵
    let mut z_high = vec![0f32; h * w];
    for y in 0..h {
        for x in 0..w {
            z_high[y * w + x] =
                900.0 + 200.0 * (x as f32 / 12.0).sin() + 150.0 * (y as f32 / 15.0).cos();
        }
    }
    let res_h =
        compute_proto_b_v2_grid(&z_high, &valid, h, w, 30.0, 30.0, &params, false, &|_, _| true)
            .unwrap();
    assert_eq!(
        res_h
            .class_grid
            .iter()
            .filter(|&&c| matches!(c, 3..=5))
            .count(),
        0
    );
    assert!(res_h
        .class_grid
        .iter()
        .any(|&c| matches!(c, 6..=8)));

    // 2) 低海拔丘陵（220–380 m + 宽平谷底）→ 严格 0% 盆地与山地，谷底归 3 丘陵下部
    let mut z_low = vec![0f32; h * w];
    for y in 0..h {
        for x in 0..w {
            let v = if (35..65).contains(&y) && (35..65).contains(&x) {
                220.0
            } else {
                300.0 + 70.0 * (x as f32 / 10.0).sin() * (y as f32 / 10.0).cos()
            };
            z_low[y * w + x] = v;
        }
    }
    let res_l =
        compute_proto_b_v2_grid(&z_low, &valid, h, w, 30.0, 30.0, &params, false, &|_, _| true)
            .unwrap();
    assert_eq!(
        res_l
            .class_grid
            .iter()
            .filter(|&&c| matches!(c, 1 | 2 | 6 | 7 | 8))
            .count(),
        0
    );
    for y in 45..55 {
        for x in 45..55 {
            assert_eq!(res_l.class_grid[y * w + x], 3);
        }
    }

    // 3) <500 m 深切峡谷 → z_macro < 500 处严格无盆地
    let h2 = 120usize;
    let w2 = 120usize;
    let mut z_canyon = vec![0f32; h2 * w2];
    for y in 0..h2 {
        let dy = (y as f32 - 60.0).abs();
        let v = if dy <= 8.0 {
            320.0
        } else {
            320.0 + ((dy - 8.0) * 35.0).clamp(0.0, 680.0)
        };
        for x in 0..w2 {
            z_canyon[y * w2 + x] = v;
        }
    }
    let valid2 = vec![true; h2 * w2];
    let res_c =
        compute_proto_b_v2_grid(&z_canyon, &valid2, h2, w2, 30.0, 30.0, &params, false, &|_, _| true)
            .unwrap();
    for i in 0..(h2 * w2) {
        if res_c.z_macro[i] < 500.0 {
            assert!(!matches!(res_c.class_grid[i], 1 | 2));
        }
    }
    assert!(res_c
        .class_grid
        .iter()
        .any(|&c| matches!(c, 6..=8)));
}

#[test]
fn basin_extraction_adaptive_ring_and_mesa_rejection() {
    let params = ProtoBParams::default();

    // 1) 四周高山环抱的闭合平底盆地 → 1 山间盆地
    let h = 140usize;
    let w = 140usize;
    let mut z_b = vec![0f32; h * w];
    let mut z_m = vec![0f32; h * w];
    for y in 0..h {
        for x in 0..w {
            let d = ((y as f32 - 70.0).powi(2) + (x as f32 - 70.0).powi(2)).sqrt();
            z_b[y * w + x] = if d <= 12.0 {
                1000.0
            } else {
                1000.0 + ((d - 12.0) * 12.0).clamp(0.0, 260.0)
            };
            z_m[y * w + x] = if d <= 12.0 {
                1400.0
            } else {
                1400.0 - ((d - 12.0) * 12.0).clamp(0.0, 260.0)
            };
        }
    }
    let valid = vec![true; h * w];
    let res_b =
        compute_proto_b_v2_grid(&z_b, &valid, h, w, 30.0, 30.0, &params, false, &|_, _| true)
            .unwrap();
    assert_eq!(res_b.class_grid[70 * w + 70], 1);

    // 2) 高台平顶山（四周跌落）→ 严禁误判盆地
    let res_m =
        compute_proto_b_v2_grid(&z_m, &valid, h, w, 30.0, 30.0, &params, false, &|_, _| true)
            .unwrap();
    for y in 62..78 {
        for x in 62..78 {
            assert!(!matches!(res_m.class_grid[y * w + x], 1 | 2));
        }
    }

    // 3) 大型宽阔盆地（直径 1500 m + 360 m 缓坡围裙）→ 自适应外环 R_ring > 600 m 检出 IB=1
    let hb = 220usize;
    let wb = 220usize;
    let mut z_big = vec![0f32; hb * wb];
    for y in 0..hb {
        for x in 0..wb {
            let d = ((y as f32 - 110.0).powi(2) + (x as f32 - 110.0).powi(2)).sqrt();
            z_big[y * wb + x] = if d <= 25.0 {
                1000.0
            } else if d <= 37.0 {
                1000.0 + (d - 25.0) * 1.2
            } else {
                1014.4 + ((d - 37.0) * 12.0).clamp(0.0, 280.0)
            };
        }
    }
    let valid_b = vec![true; hb * wb];
    let res_big =
        compute_proto_b_v2_grid(&z_big, &valid_b, hb, wb, 30.0, 30.0, &params, false, &|_, _| true)
            .unwrap();
    assert_eq!(res_big.class_grid[110 * wb + 110], 1);
    assert!(res_big.basin_stats.mean_r_ring_m.unwrap_or(0.0) > 600.0);
}

#[test]
fn sixteen_sector_valid_coverage_gate_blocks_partial_ib() {
    let hc = 100usize;
    let wc = 100usize;
    let n = hc * wc;
    let is_mtn = vec![true; n];
    let tpi1800 = vec![-15.0f32; n];

    // 1) 单侧可见 NoData → 禁止判 1 山间盆地
    let mut z_one = vec![1000.0f32; n];
    let mut valid_one = vec![false; n];
    let mut slp_one = vec![2.0f32; n];
    let mut hrel_one = vec![0.15f32; n];
    for y in 0..hc {
        for x in 0..wc {
            let i = y * wc + x;
            if x >= 60 {
                z_one[i] = 1200.0;
                slp_one[i] = 18.0;
                hrel_one[i] = 0.75;
            }
            if ((40..60).contains(&y) && (40..60).contains(&x))
                || ((35..65).contains(&y) && (60..85).contains(&x))
            {
                valid_one[i] = true;
            }
        }
    }
    let (bc_one, st_one) = extract_mountain_basins(
        &z_one, &slp_one, &hrel_one, &tpi1800, &is_mtn, &valid_one, wc, hc, 60.0, 60.0, 10.0, 150.0,
        6.0, 50.0, 20.0, 300.0,
    );
    assert_eq!(st_one.ib, 0);
    assert!(!bc_one.contains(&1));

    // 2) 图幅西北角截断 → 禁止判 1 山间盆地
    let mut z_edge = vec![1220.0f32; n];
    let mut slp_edge = vec![18.0f32; n];
    let mut hrel_edge = vec![0.75f32; n];
    for y in 0..12 {
        for x in 0..12 {
            let i = y * wc + x;
            z_edge[i] = 1000.0;
            slp_edge[i] = 2.0;
            hrel_edge[i] = 0.15;
        }
    }
    let valid_all = vec![true; n];
    let (bc_edge, st_edge) = extract_mountain_basins(
        &z_edge, &slp_edge, &hrel_edge, &tpi1800, &is_mtn, &valid_all, wc, hc, 60.0, 60.0, 10.0, 150.0,
        6.0, 50.0, 20.0, 300.0,
    );
    assert_eq!(st_edge.ib, 0);
    assert!(!bc_edge.contains(&1));

    // 3) 完整 16 方位闭合 → 判 1 山间盆地
    let mut z_full = vec![1220.0f32; n];
    let mut slp_full = vec![18.0f32; n];
    let mut hrel_full = vec![0.75f32; n];
    for y in 0..hc {
        for x in 0..wc {
            let d = ((y as f32 - 50.0).powi(2) + (x as f32 - 50.0).powi(2)).sqrt();
            if d <= 8.0 {
                let i = y * wc + x;
                z_full[i] = 1000.0;
                slp_full[i] = 2.0;
                hrel_full[i] = 0.15;
            }
        }
    }
    let (bc_full, st_full) = extract_mountain_basins(
        &z_full, &slp_full, &hrel_full, &tpi1800, &is_mtn, &valid_all, wc, hc, 60.0, 60.0, 10.0, 150.0,
        6.0, 50.0, 20.0, 300.0,
    );
    assert_eq!(st_full.ib, 1);
    assert_eq!(bc_full[50 * wc + 50], 1);
}

#[test]
fn proto_b_v21_rejects_narrow_valley_and_low_rim_flat() {
    let hc = 120usize;
    let wc = 120usize;
    let n = hc * wc;
    let is_mtn = vec![true; n];
    let valid_all = vec![true; n];
    let tpi1800 = vec![-15.0f32; n];

    // 1) 窄谷底（宽 240 m < 300 m）：两翼抬升 >=50 m 但不达宽谷最小谷底宽门槛 → 拒绝
    let mut z_narrow = vec![1200.0f32; n];
    let mut slp_narrow = vec![15.0f32; n];
    let mut hrel_narrow = vec![0.75f32; n];
    for y in 40..80 {
        for x in 56..64 {
            let i = y * wc + x;
            z_narrow[i] = 1000.0;
            slp_narrow[i] = 2.0;
            hrel_narrow[i] = 0.15;
        }
    }
    let (bc_n, st_n) = extract_mountain_basins(
        &z_narrow, &slp_narrow, &hrel_narrow, &tpi1800, &is_mtn, &valid_all, wc, hc, 30.0, 30.0,
        10.0, 150.0, 6.0, 50.0, 20.0, 300.0,
    );
    assert_eq!(st_n.total, 0);
    assert!(st_n.rejected.not_enclosed >= 1);
    assert!(bc_n.iter().all(|&v| v == 0));

    // 2) 低围限平地（周围仅高出 25 m < 50 m，坡度 8° > 6°）→ 拒绝
    let mut z_low = vec![1025.0f32; n];
    let mut slp_low = vec![8.0f32; n];
    let mut hrel_low = vec![0.20f32; n];
    for y in 40..80 {
        for x in 40..80 {
            let i = y * wc + x;
            z_low[i] = 1000.0;
            slp_low[i] = 2.0;
            hrel_low[i] = 0.15;
        }
    }
    let (bc_l, st_l) = extract_mountain_basins(
        &z_low, &slp_low, &hrel_low, &tpi1800, &is_mtn, &valid_all, wc, hc, 30.0, 30.0, 33.3, 150.0,
        6.0, 50.0, 20.0, 300.0,
    );
    assert_eq!(st_l.total, 0);
    assert!(st_l.rejected.not_enclosed >= 1);
    assert!(bc_l.iter().all(|&v| v == 0));
}

#[test]
fn proto_b_v21_min_area_33_3_ha_and_narrow_arm_pruning() {
    let hc = 120usize;
    let wc = 120usize;
    let n = hc * wc;
    let is_mtn = vec![true; n];
    let valid_all = vec![true; n];
    let tpi1800 = vec![-15.0f32; n];

    // 1) 面积约 28.8 ha (< 33.3 ha 默认门槛) → 被 small 拒绝
    let mut z_sm = vec![1200.0f32; n];
    let mut slp_sm = vec![18.0f32; n];
    let mut hrel_sm = vec![0.75f32; n];
    for y in 44..60 {
        for x in 40..60 {
            let i = y * wc + x;
            z_sm[i] = 1000.0;
            slp_sm[i] = 2.0;
            hrel_sm[i] = 0.15;
        }
    }
    let (bc_sm, st_sm) = extract_mountain_basins(
        &z_sm, &slp_sm, &hrel_sm, &tpi1800, &is_mtn, &valid_all, wc, hc, 30.0, 30.0, 33.3, 150.0,
        6.0, 50.0, 20.0, 300.0,
    );
    assert_eq!(st_sm.total, 0);
    assert!(st_sm.rejected.small >= 1);
    assert!(bc_sm.iter().all(|&v| v == 0));

    // 2) 主体盆地（约 57.6 ha）+ 细长窄臂（宽 3 px = 90 m < 150 m，长 20 px）→ 窄臂被剪除
    let mut z_arm = vec![1200.0f32; n];
    let mut slp_arm = vec![18.0f32; n];
    let mut hrel_arm = vec![0.75f32; n];
    for y in 45..70 {
        for x in 35..61 {
            let i = y * wc + x;
            z_arm[i] = 1000.0;
            slp_arm[i] = 2.0;
            hrel_arm[i] = 0.15;
        }
    }
    for y in 56..59 {
        for x in 61..81 {
            let i = y * wc + x;
            z_arm[i] = 1000.0;
            slp_arm[i] = 2.0;
            hrel_arm[i] = 0.15;
        }
    }
    let (bc_arm, st_arm) = extract_mountain_basins(
        &z_arm, &slp_arm, &hrel_arm, &tpi1800, &is_mtn, &valid_all, wc, hc, 30.0, 30.0, 33.3,
        150.0, 6.0, 50.0, 20.0, 300.0,
    );
    assert_eq!(st_arm.ib, 1);
    assert_eq!(bc_arm[57 * wc + 48], 1);
    assert_eq!(bc_arm[57 * wc + 75], 0);
    assert!(st_arm.pruned_ha > 0.0);
}

#[test]
fn hc05_summit_flat_never_basin_or_lower() {
    let h = 160usize;
    let w = 160usize;
    let mut z = vec![0f32; h * w];
    for y in 0..h {
        for x in 0..w {
            let d = ((y as f32 - 80.0).powi(2) + (x as f32 - 80.0).powi(2)).sqrt();
            let mut v = if d <= 34.0 {
                1000.0
            } else {
                1000.0 + ((d - 34.0) * 14.0).clamp(0.0, 260.0)
            };
            if d <= 7.0 {
                v = 1180.0;
            } else if d <= 13.0 {
                v = 1180.0 - (d - 7.0) * 30.0;
            }
            z[y * w + x] = v;
        }
    }
    let valid = vec![true; h * w];
    let res = compute_proto_b_v2_grid(
        &z,
        &valid,
        h,
        w,
        30.0,
        30.0,
        &ProtoBParams::default(),
        false,
        &|_, _| true,
    )
    .unwrap();
    for y in 78..83 {
        for x in 78..83 {
            let c = res.class_grid[y * w + x];
            assert!(
                !matches!(c, 1 | 2 | 3 | 6),
                "HC-05 违规: ({y},{x})={c}"
            );
        }
    }
    assert!(matches!(res.class_grid[80 * w + 58], 1 | 2));
}

#[test]
fn level3_slope_guard_and_min_expected_risk_and_hc05() {
    let params = ProtoBParams::default();

    // 1) 盆地坡度守卫：<= 8.5° 通过，> 8.5° 拦截回落 6 山地坡下
    let mut p_basin = [0.0; 9];
    p_basin[2] = 0.85;
    p_basin[6] = 0.15;
    let flat_feat = ParcelFeatures {
        h_rel_core: 0.20,
        h_rel_ring: 0.22,
        z_macro_core: 1200.0,
        z_macro_ring: 1200.0,
        rel_macro_core: 220.0,
        rel_macro_ring: 220.0,
        tpi300_core: -12.0,
        tpi1800_core: -18.0,
        slp_core_deg: 5.0,
        p_core: p_basin,
        p_ring: p_basin,
        is_subpixel: false,
        n_valid_px: 10,
    };
    let out_flat = classify_parcel_features(&flat_feat, &params);
    assert_eq!(out_flat.code, 2);
    assert!(!out_flat.guard_intercepted);

    let mut steep_feat = flat_feat.clone();
    steep_feat.slp_core_deg = 11.1;
    let out_steep = classify_parcel_features(&steep_feat, &params);
    assert_eq!(out_steep.code, 6);
    assert!(out_steep.guard_intercepted);

    // 2) Level-3 HC-05 图斑护栏
    let mut summit_feat = flat_feat;
    summit_feat.h_rel_core = 0.78;
    summit_feat.h_rel_ring = 0.72;
    summit_feat.tpi300_core = 25.0;
    summit_feat.slp_core_deg = 3.0;
    let out_summit = classify_parcel_features(&summit_feat, &params);
    assert_eq!(out_summit.code, 8);
    assert!(out_summit.hc05_summit);

    // 3) 最小期望隶属度风险判别：F_6=0.75, F_7=0.65, F_8=0.47（非对称代价保护）
    // 当 p(6)=0.40, p(7)=0.20, p(8)=0.40 时，选 7 的期望风险 (0.4*0.10 + 0.4*0.18 = 0.112)
    // 显著低于选 6 (0.2*0.10 + 0.4*0.28 = 0.132) 与选 8 (0.4*0.28 + 0.2*0.18 = 0.148)
    let (best_c, _conf) = min_expected_risk_choice(&[(6, 0.40), (7, 0.20), (8, 0.40)]);
    assert_eq!(best_c, 7);
}

#[test]
fn same_slope_monotonicity() {
    let h = 120usize;
    let w = 120usize;
    let mut z = vec![0f32; h * w];
    for y in 0..h {
        for x in 0..w {
            z[y * w + x] =
                1100.0 + 200.0 * (2.0 * std::f32::consts::PI * x as f32 / 60.0).sin();
        }
    }
    let valid = vec![true; h * w];
    let res = compute_proto_b_v2_grid(
        &z,
        &valid,
        h,
        w,
        30.0,
        30.0,
        &ProtoBParams::default(),
        false,
        &|_, _| true,
    )
    .unwrap();
    let mean_of = |field: &[f32], code: u8| -> f64 {
        let (s, c) = res
            .class_grid
            .iter()
            .zip(field.iter())
            .filter(|(&cls, _)| cls == code)
            .fold((0.0f64, 0usize), |(acc, cnt), (_, &v)| (acc + v as f64, cnt + 1));
        assert!(c > 0, "缺少类别 {code}");
        s / c as f64
    };
    assert!(mean_of(&res.h_rel, 6) < mean_of(&res.h_rel, 7));
    assert!(mean_of(&res.h_rel, 7) < mean_of(&res.h_rel, 8));
    assert!(mean_of(&z, 6) < mean_of(&z, 7));
    assert!(mean_of(&z, 7) < mean_of(&z, 8));
}

#[test]
fn nodata_preserved_and_5m_single_valid_pixel_not_lost() {
    let h = 2001usize;
    let w = 2000usize;
    let mut z = vec![900.0f32; h * w];
    let mut valid = vec![true; h * w];
    for y in 102..108 {
        for x in 102..108 {
            valid[y * w + x] = false;
            z[y * w + x] = f32::NAN;
        }
    }
    valid[105 * w + 105] = true;
    z[105 * w + 105] = 900.0;

    let res = compute_proto_b_v2_grid(
        &z,
        &valid,
        h,
        w,
        5.0,
        5.0,
        &ProtoBParams::default(),
        true,
        &|_, _| true,
    )
    .unwrap();
    assert!(res.work_factor > 1);
    let n_cls_valid = res.class_grid.iter().filter(|&&c| c != 0).count();
    let n_src_valid = valid.iter().filter(|&&b| b).count();
    assert_eq!(n_cls_valid, n_src_valid);
    assert!((1..=8).contains(&res.class_grid[105 * w + 105]));
    assert_eq!(res.class_grid[102 * w + 102], 0);
}

#[test]
fn determinism_and_output_collision_guard() {
    let h = 80usize;
    let w = 80usize;
    let mut z = vec![0f32; h * w];
    for y in 0..h {
        for x in 0..w {
            z[y * w + x] = 850.0 + 180.0 * (x as f32 / 14.0).sin() + 120.0 * (y as f32 / 16.0).cos();
        }
    }
    let valid = vec![true; h * w];
    let shape = RasterShape {
        width: w,
        height: h,
        resolution_m: 30.0,
    };
    let o1 = run_arrays_for_test(&z, &valid, shape, &Params::default()).unwrap();
    let o2 = run_arrays_for_test(&z, &valid, shape, &Params::default()).unwrap();
    assert_eq!(o1.terrain, o2.terrain);

    // 写前碰撞保护
    let dem_p = std::path::Path::new("E:/_fake_dir/terrain_position.tif");
    let out_dir = std::path::Path::new("E:/_fake_dir");
    let err = assert_outputs_not_colliding_dem(dem_p, out_dir, true);
    assert!(err.is_err());
    assert!(err.unwrap_err().to_string().contains("安全拦截"));
}
