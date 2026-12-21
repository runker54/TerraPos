//! 真 DEM 阶段计时器（Proto-B v2）
use std::sync::atomic::AtomicBool;
use std::time::Instant;

fn main() {
    let params = topo_core::pipeline::Params {
        dem_path: "../data/dem.tif".into(),
        out_dir: "../data/validation_out/dem_timing".into(),
        ..Default::default()
    };
    let cancelled = AtomicBool::new(false);
    let t0 = Instant::now();
    let r = topo_core::pipeline::run(
        &params,
        &|p| {
            println!("[{:>7.2}s] {:>5.1}% {}", t0.elapsed().as_secs_f32(), p.pct, p.msg);
            true
        },
        &cancelled,
    );
    match r {
        Ok(out) => {
            println!("完成，总耗时 {:.3}s", t0.elapsed().as_secs_f64());
            println!("{}", out.report);
        }
        Err(e) => {
            eprintln!("失败: {e}");
            std::process::exit(1);
        }
    }
}
