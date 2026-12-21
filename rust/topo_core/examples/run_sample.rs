//! 端到端冒烟门: 对样例 DEM 跑完整 Proto-B v2 管线, 校验 8 类契约。
//! 运行: cargo run -p topo_core --example run_sample --release

use std::sync::atomic::AtomicBool;
use topo_core::pipeline::{run, Params};
use topo_core::proto_b_v2::CLASS_NAMES;

fn main() {
    let out_dir = std::env::var("TOPOSUITE_SAMPLE_OUT")
        .unwrap_or_else(|_| "target/verify_out".into());
    let params = Params {
        dem_path: "sample/sample_dem.tif".into(),
        out_dir,
        ..Default::default()
    };
    let cancelled = AtomicBool::new(false);
    let t0 = std::time::Instant::now();
    let out = run(
        &params,
        &|p| {
            println!("[{:>5.1}%] {:<10} {}", p.pct, p.stage, p.msg);
            true
        },
        &cancelled,
    )
    .expect("pipeline failed");
    println!("\n耗时: {:.3}s", t0.elapsed().as_secs_f64());
    println!("{}", out.report);

    let mut cnt = [0u64; 256];
    for &c in &out.terrain {
        cnt[c as usize] += 1;
    }
    let total = out.terrain.len();
    let valid = total - cnt[0] as usize;

    // Proto-B v2 8 类契约断言
    assert!(
        out.terrain.iter().all(|&c| c <= 8),
        "输出码超出 0..=8 范围"
    );
    assert_eq!(valid, out.raster_report.total_valid_px, "有效像元数不一致");
    assert!(cnt[3] + cnt[6] > 0, "缺少下部坡位(3/6)");
    assert!(cnt[4] + cnt[7] > 0, "缺少中部坡位(4/7)");
    assert!(cnt[5] + cnt[8] > 0, "缺少上部坡位(5/8)");
    for code in 3u8..=8 {
        let pct = 100.0 * cnt[code as usize] as f64 / valid as f64;
        assert!(
            pct <= 90.0,
            "非盆地类别 {code} 占有效像元 {pct:.1}% > 90%"
        );
    }

    println!("\n类别分布 (共 {total} 像元, 有效 {valid}):");
    for (code, name) in CLASS_NAMES {
        println!(
            "  {} {:<6} {:>10}  {:>5.2}%",
            code,
            name,
            cnt[code as usize],
            100.0 * cnt[code as usize] as f64 / valid as f64
        );
    }
}
