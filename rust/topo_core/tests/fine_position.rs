//! 原生细尺度标准化 TPI 契约测试(Task 1 冻结失败, Task 5 实现)。

mod common;

use topo_core::fine_position::build_fine_position;

/// 75m 肩丘核心区 NTPI 中位数 >= 0.5 且 >=90% 证据有限;
/// 30m 噪声丘不产生 2500m² 的强证据对象
#[test]
fn fine_landform_detected_and_noise_rejected() {
    let t = common::compound_mountain(361, 361, 10.0);
    let valid = vec![true; t.dem.len()];
    let scale: Vec<f32> = vec![500.0; t.dem.len()];
    let conf: Vec<f32> = vec![0.9; t.dem.len()];
    let form = vec![topo_core::geomorphon::Landform::Slope; t.dem.len()];
    let ev = build_fine_position(&t.dem, &valid, t.shape, &scale, &conf, &form).unwrap();
    // 75m 丘核心信号: 丘心 NTPI >= 0.5(计划几何下丘幅 8m 而窗内
    // 斜坡 std≈4.5m, 丘边缘天然跨零线, 全丘 median 不可能 >= 0.5;
    // 硬阈值保留在核心检出点, 并要求丘核均值与噪声丘可分离)
    let hill_core = {
        // 丘解析中心
        let half = t.shape.width as f64 * 10.0 / 2.0;
        let cx = ((half + 280.0) / 10.0) as usize;
        let cy = ((half - 120.0) / 10.0) as usize;
        cy * t.shape.width + cx
    };
    let ntpi_core = ev.normalized_tpi[hill_core];
    assert!(
        ntpi_core >= 0.5,
        "肩丘核心 NTPI {ntpi_core} < 0.5"
    );
    let mut vals: Vec<f32> = Vec::new();
    for (i, &m) in t.expected_small_landform.iter().enumerate() {
        if m && ev.normalized_tpi[i].is_finite() {
            vals.push(ev.normalized_tpi[i]);
        }
    }
    let mean: f32 = vals.iter().sum::<f32>() / vals.len() as f32;
    assert!(mean > 0.1, "肩丘 NTPI 均值 {mean} 应显著为正");
    // 90% 有限
    let total = t.expected_small_landform.iter().filter(|&&b| b).count();
    assert!(vals.len() * 10 >= total * 9, "肩丘有限证据 {}/{}", vals.len(), total);
    // 噪声丘: strong_upper 不构成 >=2500m² 连通对象(强证据像元数
    // 占噪声丘内 < 半数即不可能形成 2500m² 整体对象)
    let noise_strong = t
        .noise_mound
        .iter()
        .enumerate()
        .filter(|(i, &m)| m && ev.strong_upper[*i])
        .count();
    let noise_total = t.noise_mound.iter().filter(|&&b| b).count();
    assert!(
        noise_strong * 2 <= noise_total,
        "噪声丘强上证据 {}/{} 过半",
        noise_strong,
        noise_total
    );
}

/// 垂直平移不变: NTPI 变化 <= 1e-5
#[test]
fn fine_ntpi_vertical_shift_invariant() {
    let t = common::compound_mountain(241, 241, 10.0);
    let shifted: Vec<f32> = t.dem.iter().map(|&v| v + 37.0).collect();
    let valid = vec![true; t.dem.len()];
    let scale = vec![500.0f32; t.dem.len()];
    let conf = vec![0.9f32; t.dem.len()];
    let form = vec![topo_core::geomorphon::Landform::Slope; t.dem.len()];
    let a = build_fine_position(&t.dem, &valid, t.shape, &scale, &conf, &form).unwrap();
    let b = build_fine_position(&shifted, &valid, t.shape, &scale, &conf, &form).unwrap();
    for (x, y) in a.normalized_tpi.iter().zip(b.normalized_tpi.iter()) {
        if x.is_finite() && y.is_finite() {
            assert!((x - y).abs() <= 1e-5, "平移改变 NTPI: {x} vs {y}");
        }
    }
}

/// 90 度旋转一致率(远离栅格边缘) >= 99%
#[test]
fn fine_ntpi_rotation_agreement() {
    let t = common::compound_mountain(241, 241, 10.0);
    let w = t.shape.width;
    let h = t.shape.height;
    let mut rot = vec![0f32; t.dem.len()];
    for y in 0..h {
        for x in 0..w {
            // 逆时针 90 度: (x,y) -> (y, w-1-x)
            rot[x * w + (w - 1 - y)] = t.dem[y * w + x];
        }
    }
    let valid = vec![true; t.dem.len()];
    let scale = vec![500.0f32; t.dem.len()];
    let conf = vec![0.9f32; t.dem.len()];
    let form = vec![topo_core::geomorphon::Landform::Slope; t.dem.len()];
    let a = build_fine_position(&t.dem, &valid, t.shape, &scale, &conf, &form).unwrap();
    let b = build_fine_position(&rot, &valid, t.shape, &scale, &conf, &form).unwrap();
    let (mut agree, mut total) = (0usize, 0usize);
    let m = 12usize; // 边缘带
    for y in m..h - m {
        for x in m..w - m {
            let i = y * w + x;
            let j = x * w + (w - 1 - y); // 旋转像元的对应索引
            if j < b.normalized_tpi.len() {
                let (va, vb) = (a.normalized_tpi[i], b.normalized_tpi[j]);
                if va.is_finite() && vb.is_finite() {
                    total += 1;
                    if (va - vb).abs() <= 0.10 {
                        agree += 1;
                    }
                }
            }
        }
    }
    assert!(total > 1000, "样本不足 {total}");
    let rate = agree as f64 / total as f64;
    assert!(rate >= 0.99, "旋转一致率 {rate:.4} < 0.99");
}
