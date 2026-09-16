//! 真 DEM 阶段计时器(诊断性能热点)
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
    let r = topo_core::pipeline::run(&params, &|p| {
        println!("[{:>8.1}s] {:>5.1}% {}", t0.elapsed().as_secs_f32(), p.pct, p.msg);
        true
    }, &cancelled);
    println!("结果: {:?}", r.map(|_| ()));
}
