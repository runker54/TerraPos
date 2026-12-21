# TerraPos 桌面应用（Rust · v0.2.0）

`eframe/egui` 桌面应用 + `topo_core` 纯 Rust 算法库（无 GDAL / ArcGIS / Python 依赖，静态链接 CRT，单文件免安装）。

## 构建与质量门

```bash
cargo test --release
cargo clippy --release --all-targets -- -D warnings
cargo build --release
# 产物: target/release/topo_app.exe
```

## 命令行批处理（无头模式）

```bash
target/release/topo_app.exe --cli --dem <input.tif> --out <out_dir> [--no-diagnostics]
```

## 核心模块（topo_core）

| 模块 | 内容 |
|---|---|
| `proto_b_v2` | `Proto-B v2` 西南区 8 类地形部位完整引擎（Level-1A/2/1B/2B 全域栅格 + Level-3 图斑核环精判/8.5°坡度守卫/最小期望风险 API） |
| `geotiff` | 轻量 GeoTIFF 读写（含 tag `34735/34736/34737/42113` 完整透传与 8 色调色板写出） |
| `input` | 投影米制坐标系与尺寸校验 |
| `pipeline` | 参数模型、写前输入碰撞保护、单次读 DEM 编排与 JSON/文本统计报告 |
| `terrain` | 预览高程分层设色与山体阴影渲染 |
