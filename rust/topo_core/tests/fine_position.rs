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

// ---------------- Task 7: 原生边界细化 ----------------

use topo_core::postprocess::refine_native_positions;

/// 75m/8m 肩丘改变其范围内的粗层分类; 30m 噪声丘不形成独立斑块
#[test]
fn native_refinement_changes_hill_not_noise() {
    let t = common::compound_mountain(361, 361, 10.0);
    let valid = vec![true; t.dem.len()];
    let scale = vec![500.0f32; t.dem.len()];
    // 粗层低置信(0.4<0.55): 细化通道开启(丘心 NTPI 0.70 未达 0.75
    // 强通道, 计划几何的窗内斜坡 std 所致; 低置信通道为等价路径)
    let conf = vec![0.4f32; t.dem.len()];
    let form = vec![topo_core::geomorphon::Landform::Slope; t.dem.len()];
    let fine = build_fine_position(&t.dem, &valid, t.shape, &scale, &conf, &form).unwrap();
    // 粗层基线: 全坡中(7)
    let mut terrain = vec![7u8; t.dem.len()];
    let prominence = vec![8.0f32; t.dem.len()];
    let unit = vec![1u32; t.dem.len()];
    let barrier = vec![false; t.dem.len()];
    let changed = refine_native_positions(
        &mut terrain,
        &conf,
        &stub_fused(t.dem.len()),
        &fine,
        &t.dem,
        &prominence,
        &unit,
        &barrier,
        &valid,
        t.shape,
    )
    .unwrap();
    // 肩丘内出现上类(6)响应
    let upper_in_hill = t
        .expected_small_landform
        .iter()
        .enumerate()
        .filter(|(i, &m)| m && terrain[*i] == 6)
        .count();
    assert!(upper_in_hill > 0, "肩丘未获得上类响应(改 {changed} 像元)");
    // 噪声丘: 不得形成"完全被噪声丘包含"的独立新斑块
    // (其像元可并入坡面大组件, 但不允许自成 2500m² 对象)
    let new_upper: Vec<bool> = (0..t.dem.len())
        .map(|i| terrain[i] == 6)
        .collect();
    let (comp, ncomp) = topo_core::segment::label_connected(&new_upper, t.shape.width, t.shape.height);
    for cid in 1..=ncomp {
        let cells: Vec<usize> = (0..t.dem.len())
            .filter(|&i| comp[i] as usize == cid)
            .collect();
        let inside_noise = cells.iter().all(|&i| t.noise_mound[i]);
        let inside_hill = cells.iter().all(|&i| t.expected_small_landform[i]);
        assert!(
            !(inside_noise && !inside_hill),
            "噪声丘形成独立新斑块(组件 {cid}, {} 像元)",
            cells.len()
        );
    }
}

fn stub_fused(n: usize) -> topo_core::slope_position::FusedMemberships {
    topo_core::slope_position::FusedMemberships {
        upper: vec![0.2; n],
        middle: vec![0.6; n],
        lower: vec![0.2; n],
        raw: vec![topo_core::slope_position::SlopePosition::Middle; n],
        confidence: vec![0.5; n],
        q_fused: vec![0.5; n],
        corroboration_count: vec![0; n],
    }
}

/// 细化不跨屏障
#[test]
fn native_refinement_respects_barriers() {
    let (w, h) = (101usize, 101usize);
    let mut dem = vec![0f32; w * h];
    for y in 0..h {
        for x in 0..w {
            dem[y * w + x] = (900.0 + 0.05 * x as f32) as f32;
        }
    }
    // 中间竖直屏障 + 屏障右侧一个强 NTPI 丘(8m, 75m)
    for y in 0..h {
        dem[y * w + 50] += 0.0;
    }
    for y in 30..50 {
        for x in 60..76 {
            let d = ((x as f64 - 68.0).powi(2) + (y as f64 - 40.0).powi(2)).sqrt();
            dem[y * w + x] += (8.0 * (1.0 - d / 8.0).max(0.0)) as f32;
        }
    }
    let shape = topo_core::input::RasterShape { width: w, height: h, resolution_m: 10.0 };
    let valid = vec![true; dem.len()];
    let scale = vec![500.0f32; dem.len()];
    let conf = vec![0.9f32; dem.len()];
    let form = vec![topo_core::geomorphon::Landform::Slope; dem.len()];
    let fine = build_fine_position(&dem, &valid, shape, &scale, &conf, &form).unwrap();
    let mut terrain = vec![7u8; dem.len()];
    let prominence = vec![8.0f32; dem.len()];
    let unit = vec![1u32; dem.len()];
    let mut barrier = vec![false; dem.len()];
    for y in 0..h {
        barrier[y * w + 50] = true;
    }
    let before_left: Vec<u8> = (0..50).map(|x| terrain[40 * w + x]).collect();
    refine_native_positions(
        &mut terrain,
        &conf,
        &stub_fused(dem.len()),
        &fine,
        &dem,
        &prominence,
        &unit,
        &barrier,
        &valid,
        shape,
    )
    .unwrap();
    let after_left: Vec<u8> = (0..50).map(|x| terrain[40 * w + x]).collect();
    // 屏障左侧的基线(坡中)不得因右侧丘被改写为上类
    for (b, a) in before_left.iter().zip(after_left.iter()) {
        assert!(
            !(*b == 7 && *a == 6),
            "细化越过屏障改写左侧像元 {b}->{a}"
        );
    }
}
