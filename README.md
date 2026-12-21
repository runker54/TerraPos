# TerraPos 地形部位划分工具 (v0.2.0)

[简体中文](README.md) | [English](README_EN.md)

纯 Rust 单文件桌面软件（零 GDAL / ArcGIS / Python 依赖，静态链接 CRT，免安装），完整集成西南区耕地质量评价官方 **`Proto-B v2`** 8 类地形部位划分引擎，与 `cultivated-land-evaluation` (`v2.2.0`) 数值口径逐像元 1:1 对齐。

## 官方 8 类地形部位编码

| 编码 | 部位名称 | 隶属度 F | 色带 | 语义 |
|---:|---|---:|---|---|
| 0 | NoData | — | 透明/黑 | 原 DEM 无效区，全程精确保留 |
| 1 | 山间盆地 | 0.86 | `#1B9E77` | 山地封闭盆地（有效方位 ≥10/16、围限 ≥0.70、伸长率 ≤4.5、PCA 轴比 ≤2.8） |
| 2 | 宽谷盆地 | 0.95 | `#38A8E0` | 山地开放宽谷冲积平坝（通过面积/全宽/抬升围限门槛） |
| 3 | 丘陵下部 | 0.84 | `#A6D96A` | 丘陵域（`z_macro < 500 m` 且起伏 `≤ 500 m`）下部及低平阶地/坡麓 |
| 4 | 丘陵中部 | 0.77 | `#66BD63` | 丘陵域中部斜坡 |
| 5 | 丘陵上部 | 0.62 | `#1A9850` | 丘陵域上部与坡顶（含 `HC-05` 高凸缓台护栏） |
| 6 | 山地坡下 | 0.75 | `#FEE08B` | 山地域（`z_macro ≥ 500 m` 或起伏 `> 500 m` 深谷）下部 |
| 7 | 山地坡中 | 0.65 | `#F48C42` | 山地域中部斜坡 |
| 8 | 山地坡上 | 0.47 | `#D73027` | 山地域上部与坡顶（含 `HC-05` 高凸缓台护栏） |

## 核心算法（`Proto-B v2` 两级物理解耦）

1. **Level-1A 宏观丘山分界**：在 `60 m` 粗层用高斯平滑高程 `z_macro`（`500 m` 官方分界）与 `300 m` ASF 表面 `1 km` 稳健起伏度 `rel_macro`（`≤500 m`）划定丘陵与山地，消除 `500 m` 等高线锯齿微孤岛；`<500 m` 但 `1 km` 起伏 `>500 m` 深切峡谷自动归山地。
2. **Level-2 连续相对坡位**：三尺度谷脊包络（`180 / 480 / 960 m`）自适应融合得 `h_rel ∈ [0, 1]`。
3. **Level-1B 山地对象级盆地**：在粗层（`≥60 m`）提取低平非高台对象，4-连通闭运算补洞 + 开运算切窄喉，按最小面积（默认 `10 ha` / `150 亩`）、最小内切全宽（默认 `150 m`）、自适应外环 `R_ring = clip(1.5·W_in, 600, 2500) m` 及 `16` 方位围限（有效方位 `≥10/16`）分离 `1 山间盆地` 与 `2 宽谷盆地`。
4. **Level-2B 零跨界正则化与护栏**：丘陵域 `{3,4,5}` 与山地斜坡域 `{6,7,8}` 独立执行 `5×5` 整型众数平滑与 `<0.81 ha` 波前吸收；栅格与图斑双层落实 `HC-05` 山顶缓台护栏（`h_rel > 0.65 & slope < 6° & TPI > +10 m`）。
5. **Level-3 核心 API（`topo_core::proto_b_v2`）**：提供图斑核环精判（核心×0.70 + ±90 m 环×0.30）、`slp_core ≤ 8.5°` 坡度守卫及基于 `C_ij = |F_i - F_j|` 的最小期望隶属度风险判别。
6. **高分大图紧凑优化**：`5 m` 级超大 DEM（`>4M` 像元）自动启用 `~30 m` 紧凑工作层并稀疏双线性回填孤立有效像元，兼顾速度、低峰值内存与源有效像元零丢失。

## 使用方式

- **桌面 GUI**：双击 `TerraPos.exe`，选择投影米制 `float32` GeoTIFF，核对参数（默认对齐官方口径）并运行。
- **无头 CLI**：
  ```bash
  TerraPos.exe --cli --dem <input.tif> --out <out_dir> [--no-diagnostics]
  ```
- **输出产物**：
  - `terrain_position.tif`（`uint8`，`nodata=0`，内嵌标准 8 色调色板与完整 GeoKeys）
  - `geomorph_subclass.tif`（地貌亚类 `1..=7`）
  - `terrain_confidence.tif`（`float32` 连续场置信度）
  - `class_report.txt` & `terrain_position_report.json`（含 8 类面积、斑块数、盆地对象统计与阶段耗时）
  - `diagnostics/`（可选：`h_rel.tif`、`z_macro.tif`、`rel_macro.tif`、`tpi300.tif`、`tpi1800.tif`、`slope_smooth.tif`、`basin_mask.tif`）

## 发布

发布包见 GitHub [Releases](https://github.com/runker54/TerraPos/releases)，当前版本说明见 [RELEASE_NOTES-v0.2.0.md](docs/RELEASE_NOTES-v0.2.0.md)。
