# TerraPos — Terrain Position Classification Tool (v0.2.0)

[简体中文](README.md) | [English](README_EN.md)

Pure-Rust, zero-dependency (no GDAL/ArcGIS/Python), statically linked desktop application implementing the **`Proto-B v2`** 8-class terrain position engine for Southwest China, aligned pixel-for-pixel with `cultivated-land-evaluation` (`v2.2.0`).

## Standard 8-Class Codes

| Code | Name (ZH) | Description | Membership F | Color |
|---:|---|---|---:|---|
| 0 | NoData | Invalid DEM cells preserved verbatim | — | Transparent/Black |
| 1 | 山间盆地 | Closed intermontane basin (`>=10/16` sectors, enclosure `>=0.70`) | 0.86 | `#1B9E77` |
| 2 | 宽谷盆地 | Open broad-valley alluvial basin | 0.95 | `#38A8E0` |
| 3 | 丘陵下部 | Hill lower slope / terrace / footslope (`z_macro < 500 m`) | 0.84 | `#A6D96A` |
| 4 | 丘陵中部 | Hill middle slope | 0.77 | `#66BD63` |
| 5 | 丘陵上部 | Hill upper slope / summit (`HC-05` guarded) | 0.62 | `#1A9850` |
| 6 | 山地坡下 | Mountain lower slope (`z_macro >= 500 m` or canyon relief `> 500 m`) | 0.75 | `#FEE08B` |
| 7 | 山地坡中 | Mountain middle slope | 0.65 | `#F48C42` |
| 8 | 山地坡上 | Mountain upper slope / summit (`HC-05` guarded) | 0.47 | `#D73027` |

## Build & Run

```bash
cd rust
cargo test --release
cargo clippy --release --all-targets -- -D warnings
cargo build --release
# GUI mode
./target/release/topo_app.exe
# Headless CLI mode
./target/release/topo_app.exe --cli --dem <input.tif> --out <out_dir>
```

See `docs/RELEASE_NOTES-v0.2.0.md` for full details on changes from `v0.0.1`.
