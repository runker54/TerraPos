//! 批量验证 runner（Proto-B v2）:
//! 1. 扫描 data/synthetic/generated/*.tif 逐场景跑完整管线;
//! 2. 跑 data/dem.tif 真 DEM。

use std::sync::atomic::AtomicBool;
use topo_core::pipeline::{run, Params};

const SCENE_DIR: &str = "../data/synthetic/generated";
const VALIDATION_OUT: &str = "../data/validation_out";
const REAL_DEM: &str = "../data/dem.tif";

fn run_one(params: &Params) -> Result<(), String> {
    let cancelled = AtomicBool::new(false);
    run(
        params,
        &|p| {
            print!("\r[{:>5.1}%] {}", p.pct, p.msg);
            true
        },
        &cancelled,
    )
    .map(|_| ())
    .map_err(|e| e.to_string())
}

fn main() {
    let mut failed = 0usize;
    if let Ok(entries) = std::fs::read_dir(SCENE_DIR) {
        let scenes: Vec<_> = entries
            .filter_map(|e| e.ok())
            .map(|e| e.path())
            .filter(|p| {
                p.extension().map(|e| e == "tif").unwrap_or(false)
                    && !p.file_name().unwrap().to_string_lossy().ends_with("_expected.tif")
                    && !p.file_name().unwrap().to_string_lossy().starts_with("ref_")
            })
            .collect();
        for scene in &scenes {
            let name = scene.file_stem().unwrap().to_string_lossy().into_owned();
            let out_dir = format!("{VALIDATION_OUT}/synthetic/{name}");
            println!("\n== 场景 {name} ==");
            let params = Params {
                dem_path: scene.to_string_lossy().into_owned(),
                out_dir,
                ..Default::default()
            };
            if let Err(e) = run_one(&params) {
                eprintln!("场景 {name} 失败: {e}");
                failed += 1;
            }
        }
    }

    if std::path::Path::new(REAL_DEM).exists() {
        println!("\n== 真 DEM ==");
        let params = Params {
            dem_path: REAL_DEM.to_string(),
            out_dir: format!("{VALIDATION_OUT}/dem"),
            ..Default::default()
        };
        if let Err(e) = run_one(&params) {
            eprintln!("真 DEM 失败: {e}");
            failed += 1;
        }
    }

    if failed > 0 {
        eprintln!("\n{failed} 个运行失败");
        std::process::exit(1);
    }
    println!("\n全部运行完成");
}
