# Original-Code Fusion Terrain Optimization Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Correct the current real-DEM failure by splitting oversized hydrological units with adaptive peak watersheds, fusing hydrological/unit/fine-TPI position evidence, and rebuilding basin detection as spatially connected closed-basin and open-wide-valley branches.

**Architecture:** Preserve the DEM-only hydrology and multiscale framework, but replace whole-network chain labels with stream reaches and intersect hydrological slope units with adaptive mountain watersheds. Calculate coarse hydrological and robust unit positions, add native-resolution standardized TPI evidence, require corroboration before assigning upper/lower extremes, and classify basin objects through two geomorphically distinct branches before constrained reconstruction.

**Tech Stack:** Rust 1.94.1, Cargo, Rayon, existing `topo_core` GeoTIFF/filter/hydrology modules; Python 3.10.11 at `D:/worker_code/.venvgis/Scripts/python.exe` with GDAL, NumPy, SciPy, matplotlib, and Pillow already installed.

## Global Constraints

- Source of truth: `docs/superpowers/specs/2026-09-15-original-code-fusion-optimization-design.md`, followed by the approved base design.
- Runtime input remains one Float32 DEM in a projected metre CRS; no external river, catchment, land-cover, ArcPy output, or labels.
- Effective codes remain `0,1,3,4,5,6,7,8`; code 2 is reserved and must never be emitted.
- The minimum independent landform width is 50–100 m. Features narrower than 50 m may move a boundary but cannot form a new complete slope unit.
- Do not restore fixed 101×101 TPI, fixed 500 m peak spacing, Euclidean-nearest river elevation, target area ratios, or a legacy execution branch.
- All physical thresholds stay in metres or square metres and are converted to pixels exactly once in their owning function.
- Do not add dependencies. Stop and ask Manba if an external crate or Python package becomes necessary.
- Preserve boundary NoData and restore it as code 0 in every categorical output.
- Peak memory on `data/dem.tif` must remain at or below 6 GiB; process native-resolution scale layers sequentially.
- Any failed hard gate blocks packaging, push, and GitHub Release replacement. It cannot be reclassified as a known limitation.
- Python scripts retain top-of-file constants and no command-line parameters.

---

## Target File Map

| Path | Change responsibility |
|---|---|
| `rust/topo_core/src/hydro.rs` | Stream node/reach graph and first-reach contributing labels |
| `rust/topo_core/src/ridge.rs` | Reach-based divide evidence instead of whole-network connected chains |
| `rust/topo_core/src/segment.rs` | Scale-aware peaks, prominence filter, barrier-constrained watershed |
| `rust/topo_core/src/slope_unit.rs` | Hydrological/mountain-unit intersection, robust unit position, explicit `q_hydro` |
| `rust/topo_core/src/fine_position.rs` | Native six-scale standardized TPI and selected 50–250 m evidence |
| `rust/topo_core/src/slope_position.rs` | Three-source fusion and corroborated extreme classification |
| `rust/topo_core/src/postprocess.rs` | Upper/lower contact repair and minimum native patch geometry |
| `rust/topo_core/src/basin.rs` | Adaptive micro-relief, two basin branches, connected objects, reject reasons |
| `rust/topo_core/src/pipeline.rs` | New products, native refinement, diagnostics, object report |
| `rust/topo_core/src/lib.rs` | Export `fine_position` |
| `rust/topo_app/src/main.rs` | Preview and help text for new diagnostics; no new basic parameters |
| `rust/topo_core/tests/hydrology.rs` | Reach graph and contributing-label tests |
| `rust/topo_core/tests/slope_geometry.rs` | Adaptive mountain units and robust unit position tests |
| `rust/topo_core/tests/fine_position.rs` | Native fine-feature detection and noise rejection |
| `rust/topo_core/tests/classification.rs` | Fusion, two-evidence gate, contact repair |
| `rust/topo_core/tests/basin_objects.rs` | Open/closed branches and connected object identity |
| `rust/topo_core/tests/end_state.rs` | Compound terrain end-state structure |
| `python/build_synthetic_dem.py` | Compound fine-on-large terrain and open-valley fixtures |
| `python/validate_terrain_result.py` | New hard structural metrics and release exit status |
| `python/render_qa_atlas.py` | Current/old/optimized real-DEM comparison panels |
| `docs/RELEASE_NOTES-v0.0.1.md` | Measured results only after all gates pass |

---

## Shared Interfaces

The tasks below use these exact public products:

```rust
// hydro.rs
pub struct StreamReachNetwork {
    pub reach_id: Vec<u32>,
    pub node_mask: Vec<bool>,
    pub contributing_reach_id: Vec<u32>,
    pub reach_count: u32,
}

// segment.rs
pub struct MountainUnits {
    pub unit_id: Vec<u32>,
    pub peak_seed: Vec<bool>,
    pub prominence_m: Vec<f32>,
    pub unit_count: u32,
}

// slope_unit.rs additions
pub struct SlopeGeometry {
    pub valley_anchor: Vec<u32>,
    pub ridge_anchor: Vec<u32>,
    pub distance_to_valley_m: Vec<f32>,
    pub distance_to_ridge_m: Vec<f32>,
    pub local_width_m: Vec<f32>,
    pub adaptive_scale_m: Vec<f32>,
    pub hand_m: Vec<f32>,
    pub q_distance: Vec<f32>,
    pub q_elevation: Vec<f32>,
    pub q_hydro: Vec<f32>,
    pub q_unit: Vec<f32>,
    pub low_confidence: Vec<bool>,
    pub shape: RasterShape,
}

// fine_position.rs
pub struct FinePositionEvidence {
    pub normalized_tpi: Vec<f32>,
    pub q_fine: Vec<f32>,
    pub slope_deg: Vec<f32>,
    pub selected_radius_m: Vec<f32>,
    pub fine_form: Vec<Landform>,
    pub strong_upper: Vec<bool>,
    pub strong_lower: Vec<bool>,
}

// slope_position.rs
pub struct FusedMemberships {
    pub upper: Vec<f32>,
    pub middle: Vec<f32>,
    pub lower: Vec<f32>,
    pub raw: Vec<SlopePosition>,
    pub confidence: Vec<f32>,
    pub q_fused: Vec<f32>,
    pub corroboration_count: Vec<u8>,
}
```

Do not retain two competing meanings for the old `relative_position` field. During Task 4 rename it to `q_hydro`; Task 10 exposes `q_fused` as the formal `relative_position.tif` and writes `q_hydro.tif` separately.

---

### Task 1: Freeze the Real Failure as Structural Regression Tests

**Files:**

- Modify: `rust/topo_core/tests/end_state.rs`
- Modify: `rust/topo_core/tests/classification.rs`
- Modify: `rust/topo_core/tests/basin_objects.rs`
- Create: `rust/topo_core/tests/fine_position.rs`

**Interfaces:**

- Consumes: current `pipeline::run_arrays_for_test`, `ArrayOutputs`, existing synthetic builders.
- Produces: failing tests named below; no production API.

- [ ] **Step 1: Add a compound fine-on-large terrain fixture**

Add `compound_mountain(width, height, res)` to `tests/common/mod.rs`. The DEM is a broad 900 m half-width ridge with a 75 m half-width, 8 m-prominence shoulder hill and a 30 m half-width, 1.5 m noise mound. Return expected masks for both small features.

```rust
pub struct CompoundTerrain {
    pub dem: Vec<f32>,
    pub shape: RasterShape,
    pub expected_small_landform: Vec<bool>,
    pub noise_mound: Vec<bool>,
}

pub fn compound_mountain(width: usize, height: usize, res: f64) -> CompoundTerrain {
    let mut dem = vec![0.0; width * height];
    let mut expected_small_landform = vec![false; dem.len()];
    let mut noise_mound = vec![false; dem.len()];
    for y in 0..height {
        for x in 0..width {
            let xm = (x as f64 + 0.5 - width as f64 / 2.0) * res;
            let ym = (y as f64 + 0.5 - height as f64 / 2.0) * res;
            let broad = 160.0 * (1.0 - (xm / 900.0).abs()).max(0.0);
            let d_small = ((xm - 280.0).powi(2) + (ym + 120.0).powi(2)).sqrt();
            let d_noise = ((xm + 220.0).powi(2) + (ym - 160.0).powi(2)).sqrt();
            let small = 8.0 * (1.0 - d_small / 75.0).max(0.0);
            let noise = 1.5 * (1.0 - d_noise / 30.0).max(0.0);
            let i = y * width + x;
            dem[i] = (800.0 + 0.01 * ym + broad + small + noise) as f32;
            expected_small_landform[i] = d_small <= 75.0;
            noise_mound[i] = d_noise <= 30.0;
        }
    }
    CompoundTerrain { dem, shape: RasterShape { width, height, resolution_m: res }, expected_small_landform, noise_mound }
}
```

- [ ] **Step 2: Add failing structure assertions**

Add tests that require: at least 90% of the expected 75 m landform belongs to a mountain unit distinct from its surrounding broad slope; the 30 m noise mound does not become an independent unit; non-barrier upper/lower direct contacts are at most 1% of all four-neighbour class boundaries; each accepted basin label is exactly one 8-connected component.

- [ ] **Step 3: Run the red tests**

Run:

```powershell
cd rust
cargo test --release --test end_state compound_mountain
cargo test --release --test classification upper_lower_contact
cargo test --release --test basin_objects object_ids_are_connected
```

Expected: compile failures for missing mountain-unit diagnostics/object IDs, or assertions showing the current structure violates the new contract.

- [ ] **Step 4: Commit only the failing contract**

```powershell
git add rust/topo_core/tests/common/mod.rs rust/topo_core/tests/end_state.rs rust/topo_core/tests/classification.rs rust/topo_core/tests/basin_objects.rs rust/topo_core/tests/fine_position.rs
git commit -m "test: capture fine terrain and basin structure failures"
```

---

### Task 2: Split Connected River Trees into Hydrological Reaches

**Files:**

- Modify: `rust/topo_core/src/hydro.rs`
- Modify: `rust/topo_core/tests/hydrology.rs`

**Interfaces:**

- Consumes: `HydroModel.flow_to`, `HydroModel.streams[0]`, `RasterShape`.
- Produces: `label_stream_reaches(...) -> Result<StreamReachNetwork>` and `HydroModel.reaches`.

- [ ] **Step 1: Write a Y-shaped river-network test**

Use a 7×7 hand-built `flow_to` grid with two tributaries joining one trunk. Assert three non-node reaches, one confluence node, distinct upstream `contributing_reach_id`, and deterministic IDs after horizontal mirroring and inverse remapping.

```rust
#[test]
fn y_network_is_split_at_confluence() {
    let (flow_to, stream, shape) = common::y_stream_network();
    let valid = vec![true; flow_to.len()];
    let net = label_stream_reaches(&flow_to, &stream, &valid, shape).unwrap();
    assert_eq!(net.reach_count, 3);
    assert_eq!(net.node_mask.iter().filter(|&&v| v).count(), 1);
    assert_ne!(net.contributing_reach_id[0], net.contributing_reach_id[6]);
}
```

- [ ] **Step 2: Run the test and verify failure**

Run: `cd rust; cargo test --release --test hydrology y_network_is_split_at_confluence`

Expected: unresolved `label_stream_reaches`.

- [ ] **Step 3: Implement reach segmentation**

Add `pub reaches: StreamReachNetwork` to `HydroModel`. For each stream cell count upstream stream neighbours `j` satisfying `flow_to[j] == i`. Mark a node when upstream count differs from one or its downstream stream cell has upstream count greater than one. Traverse unlabelled stream cells downstream until a node or existing reach; assign a new monotonically increasing ID to the traversed segment. Node cells retain `reach_id=0`.

```rust
pub fn label_stream_reaches(
    flow_to: &[u32], stream: &[bool], valid: &[bool], shape: RasterShape,
) -> Result<StreamReachNetwork> {
    let n = shape.width * shape.height;
    if flow_to.len() != stream.len() || stream.len() != valid.len() {
        return Err(CoreError::Invalid("河网 reach 输入长度不一致".into()));
    }
    if flow_to.len() != n {
        return Err(CoreError::Invalid("河网 reach 长度与网格不一致".into()));
    }
    let mut upstream_count = vec![0u8; n];
    let mut upstream_has_node = vec![false; n];
    for i in 0..n {
        if !valid[i] || !stream[i] { continue; }
        let t = flow_to[i] as usize;
        if t < n && t != i && stream[t] {
            upstream_count[t] = upstream_count[t].saturating_add(1);
        }
    }
    let node_mask: Vec<bool> = (0..n)
        .map(|i| valid[i] && stream[i] && upstream_count[i] > 1)
        .collect();
    for i in 0..n {
        if node_mask[i] {
            let t = flow_to[i] as usize;
            if t < n && t != i && stream[t] { upstream_has_node[t] = true; }
        }
    }
    let mut reach_id = vec![0u32; n];
    let mut reach_count = 0u32;
    let starts: Vec<usize> = (0..n).filter(|&i| {
        valid[i] && stream[i] && !node_mask[i]
            && (upstream_count[i] == 0 || upstream_has_node[i])
    }).collect();
    for start in starts.into_iter().chain(0..n) {
        if !valid[start] || !stream[start] || node_mask[start] || reach_id[start] != 0 {
            continue;
        }
        reach_count += 1;
        let mut cur = start;
        loop {
            if !valid[cur] || !stream[cur] || node_mask[cur] || reach_id[cur] != 0 { break; }
            reach_id[cur] = reach_count;
            let next = flow_to[cur] as usize;
            if next >= n || next == cur || !stream[next] || node_mask[next] { break; }
            cur = next;
        }
    }
    let mut contributing_reach_id = reach_id.clone();
    let mut solved: Vec<bool> = reach_id.iter().map(|&r| r != 0).collect();
    for start in 0..n {
        if !valid[start] || solved[start] { continue; }
        let mut path = Vec::new();
        let mut cur = start;
        let resolved_id = loop {
            if solved[cur] { break contributing_reach_id[cur]; }
            path.push(cur);
            let next = flow_to[cur] as usize;
            if next >= n || next == cur || !valid[next] || path.len() > n { break 0; }
            cur = next;
        };
        for i in path {
            contributing_reach_id[i] = resolved_id;
            solved[i] = true;
        }
    }
    Ok(StreamReachNetwork { reach_id, node_mask, contributing_reach_id, reach_count })
}
```

`contributing_reach_id` is assigned by downstream memoization: a non-stream cell inherits the first nonzero reach reached along `flow_to`; an outlet with no reach stays zero.

- [ ] **Step 4: Attach reaches in `build_hydro`**

Call `label_stream_reaches` after nested masks are constructed, using the finest stream. Ensure invalid cells have all-zero reach fields.

- [ ] **Step 5: Run focused and full hydrology tests**

Run: `cd rust; cargo test --release --test hydrology`

Expected: the Y-network, nesting, route, and HAND tests all pass.

- [ ] **Step 6: Commit**

```powershell
git add rust/topo_core/src/hydro.rs rust/topo_core/tests/hydrology.rs
git commit -m "fix: split dendritic streams into reach catchments"
```

---

### Task 3: Add Scale-Aware Peaks and Barrier-Constrained Mountain Watersheds

**Files:**

- Modify: `rust/topo_core/src/segment.rs`
- Modify: `rust/topo_core/src/slope_unit.rs`
- Modify: `rust/topo_core/tests/slope_geometry.rs`

**Interfaces:**

- Consumes: coarse geomorphic DEM, valid mask, `ScalePyramid`, stream/ridge barriers.
- Produces: `adaptive_mountain_units(...) -> Result<MountainUnits>`; `SlopeUnits.mountain_unit_id`; `SlopeUnits.peak_seed`.

- [ ] **Step 1: Write red tests for the 75 m and 30 m features**

Assert the 75 m, 8 m-prominence hill yields one seed and a distinct label; the 30 m, 1.5 m mound yields neither. Add a two-peak test where a stream barrier prevents one watershed from crossing into the other valley.

- [ ] **Step 2: Run and verify failure**

Run: `cd rust; cargo test --release --test slope_geometry adaptive_mountain_units`

Expected: missing `adaptive_mountain_units`.

- [ ] **Step 3: Implement per-cell seed eligibility**

```rust
pub fn adaptive_mountain_units(
    dem: &[f32], valid: &[bool], shape: RasterShape,
    pyramid: &ScalePyramid, valley: &[bool], ridge: &[bool],
) -> Result<MountainUnits>;
```

Use existing `prominence_map`. A peak at `i` is eligible when:

```rust
let radius_m = (0.20 * pyramid.characteristic_scale_m[i]).clamp(50.0, 400.0);
let prominence_min = (0.03 * pyramid.characteristic_relief_m[i]).max(3.0);
let eligible = is_peak[i] && prominence[i] >= prominence_min;
```

Perform deterministic non-maximum suppression in descending `(elevation, prominence, reverse index)` order. Suppress another eligible peak only when its Euclidean distance is below the smaller of the two adaptive radii. This retains a 50–100 m feature beside a large mountain without filling the landscape with sub-50 m seeds.

- [ ] **Step 4: Implement constrained watershed**

Extend the existing `watershed` with a new function accepting a `barrier` mask. Flood cells in descending DEM order from marker seeds; do not enqueue valley, strong-ridge, invalid, or NoData cells. Assign barrier cells zero. Fill a markerless enclosed region from its highest valid point only if its area exceeds four coarse cells.

```rust
pub fn watershed_with_barriers(
    dem: &[f32], valid: &[bool], barrier: &[bool],
    shape: RasterShape, seeds: &[usize],
) -> Result<Vec<u32>>;
```

- [ ] **Step 5: Intersect with hydrological slope units**

In `build_slope_units`, replace the current final unit label with a compact label for the tuple `(hydrological_unit_id, mountain_unit_id, aspect_partition)`. Split a hydrological unit whenever it contains at least two peak seeds, has `max(dv+dr) > 4*median(R0)`, or area exceeds `16*median(R0)^2`. Merge labels smaller than four coarse cells only to a non-barrier neighbour with the same mountain label.

- [ ] **Step 6: Run tests and commit**

Run: `cd rust; cargo test --release --test slope_geometry`

Expected: fine-feature, noise rejection, barrier, mirror, and constrained-distance tests pass.

```powershell
git add rust/topo_core/src/segment.rs rust/topo_core/src/slope_unit.rs rust/topo_core/tests/slope_geometry.rs
git commit -m "fix: split oversized slopes with adaptive mountain watersheds"
```

---

### Task 4: Calculate Robust Unit Position and Preserve Hydrological Position

**Files:**

- Modify: `rust/topo_core/src/slope_unit.rs`
- Modify: `rust/topo_core/tests/slope_geometry.rs`

**Interfaces:**

- Consumes: final `SlopeUnits.unit_id`, DEM, current hydrological anchors/distances.
- Produces: `robust_unit_position(...) -> Result<Vec<f32>>`, `SlopeGeometry.q_hydro`, `SlopeGeometry.q_unit`.

- [ ] **Step 1: Write failing robust-position tests**

Add a unit with one extreme summit spike. Assert P10 maps near 0, P90 near 1, the spike does not compress the remaining slope below 0.8, a vertical offset changes no values, and every finite output lies in `[0,1]`.

- [ ] **Step 2: Run and verify failure**

Run: `cd rust; cargo test --release --test slope_geometry robust_unit_position`

Expected: unresolved function.

- [ ] **Step 3: Implement one-pass per-unit quantiles**

```rust
pub fn robust_unit_position(
    dem: &[f32], valid: &[bool], unit_id: &[u32],
) -> Result<Vec<f32>> {
    let max_id = unit_id.iter().copied().max().unwrap_or(0) as usize;
    let mut values = vec![Vec::<f32>::new(); max_id + 1];
    for i in 0..dem.len() {
        if valid[i] && unit_id[i] > 0 { values[unit_id[i] as usize].push(dem[i]); }
    }
    let mut bounds = vec![(f32::NAN, f32::NAN); max_id + 1];
    for (id, z) in values.iter_mut().enumerate().skip(1) {
        z.sort_by(|a, b| a.total_cmp(b));
        if !z.is_empty() {
            bounds[id] = (quantile(z, 0.10), quantile(z, 0.90));
        }
    }
    Ok((0..dem.len()).map(|i| {
        let id = unit_id[i] as usize;
        let (lo, hi) = bounds.get(id).copied().unwrap_or((f32::NAN, f32::NAN));
        if valid[i] && id > 0 && hi > lo { ((dem[i] - lo) / (hi - lo + 0.1)).clamp(0.0, 1.0) } else { f32::NAN }
    }).collect())
}
```

Define `quantile` in the same module as linear interpolation between adjacent sorted values; do not use modulo indexing.

- [ ] **Step 4: Rename and expose position fields**

Rename the old `relative_position` calculation to `q_hydro`. Store `q_unit` from the function above. Keep `q_distance` and `q_elevation` for internal diagnostics. Delete all old callers of `relative_position`; do not add an alias.

- [ ] **Step 5: Run and commit**

Run: `cd rust; cargo test --release --test slope_geometry`

Expected: all slope geometry tests pass.

```powershell
git add rust/topo_core/src/slope_unit.rs rust/topo_core/tests/slope_geometry.rs
git commit -m "feat: add robust position inside adaptive mountain units"
```

---

### Task 5: Compute Native Standardized TPI at 50–250 m

**Files:**

- Create: `rust/topo_core/src/fine_position.rs`
- Modify: `rust/topo_core/src/geomorphon.rs`
- Modify: `rust/topo_core/src/lib.rs`
- Modify: `rust/topo_core/tests/fine_position.rs`

**Interfaces:**

- Consumes: native geomorphic DEM, native valid mask, upsampled `adaptive_scale_m`, upsampled coarse confidence and form.
- Produces: `build_fine_position(...) -> Result<FinePositionEvidence>`.

- [ ] **Step 1: Write red detection and invariance tests**

On the compound terrain assert median NTPI inside the 75 m hill is at least 0.5, at least 90% of its core has finite evidence, the 30 m mound never creates a 2500 m² strong-evidence object, vertical shift changes NTPI by at most `1e-5`, and 90° rotation agreement is at least 99% away from raster edges.

- [ ] **Step 2: Run and verify failure**

Run: `cd rust; cargo test --release --test fine_position`

Expected: missing module `fine_position`.

- [ ] **Step 3: Implement integral-image mean and standard deviation**

Use Float64 summed-area tables for value, squared value, and valid count. For each of radii `[50,75,100,150,200,250] m`, calculate square-window mean/std without allocating six simultaneous layers. A window is valid only when at least 80% of its cells are valid.

```rust
pub const FINE_RADII_M: [f64; 6] = [50.0, 75.0, 100.0, 150.0, 200.0, 250.0];

pub fn build_fine_position(
    dem: &[f32], valid: &[bool], shape: RasterShape,
    adaptive_scale_m: &[f32], coarse_confidence: &[f32],
    coarse_form_native: &[Landform],
) -> Result<FinePositionEvidence>;
```

For each radius, write results only for cells whose `r_fine=clip(0.15*R*,50,250)` is nearest that radius. Calculate `NTPI=(z-mean)/(std+0.1)` and `q_fine=0.5+0.25*tanh(NTPI)`.

- [ ] **Step 4: Add fine direction flags**

Calculate native Horn slope once. Initialize `fine_form` from `coarse_form_native`. For cells where `coarse_confidence<0.55` or `abs(NTPI)>=0.50`, replace it with a native geomorphon using `search_m=selected_radius_m`, `skip_m=max(10,0.05*search_m)`, and `flat_deg=3`. Set `strong_upper = NTPI>=0.50`; set `strong_lower = NTPI<=-0.50`. Do not create a new unit solely from these booleans; Task 7 applies area/width/prominence constraints.

- [ ] **Step 5: Run and commit**

Run: `cd rust; cargo test --release --test fine_position`

Expected: detection, noise, translation, and rotation tests pass.

```powershell
git add rust/topo_core/src/fine_position.rs rust/topo_core/src/geomorphon.rs rust/topo_core/src/lib.rs rust/topo_core/tests/fine_position.rs
git commit -m "feat: recover native fine terrain with adaptive standardized tpi"
```

---

### Task 6: Fuse Hydrological, Unit, TPI, and Morphological Evidence

**Files:**

- Modify: `rust/topo_core/src/slope_position.rs`
- Modify: `rust/topo_core/tests/classification.rs`

**Interfaces:**

- Consumes: native/upscaled `q_hydro`, `q_unit`, complete `FinePositionEvidence`, valid mask.
- Produces: `classify_fused_positions(...) -> Result<FusedMemberships>`.

- [ ] **Step 1: Write failing evidence-gate tests**

Test these exact cases: high `q_fused` with only one upper indicator stays middle; high `q_fused` with two upper indicators becomes upper; low `q_fused` with two lower indicators becomes lower; conflicting upper/lower evidence stays middle; missing one continuous source renormalizes remaining weights; missing all sources returns middle with zero confidence.

```rust
#[test]
fn one_extreme_indicator_is_not_enough() {
    let out = classify_one(FusedInput {
        q_hydro: 0.80, q_unit: 0.52, q_fine: 0.52,
        ntpi: 0.10, form: Landform::Slope, valid: true,
    });
    assert_eq!(out.raw[0], SlopePosition::Middle);
    assert_eq!(out.corroboration_count[0], 1);
}
```

- [ ] **Step 2: Run the focused red test**

Run: `cd rust; cargo test --release --test classification evidence_gate`

Expected: missing `classify_fused_positions`.

- [ ] **Step 3: Define the fused input**

```rust
pub struct FusedPositionInput<'a> {
    pub q_hydro: &'a [f32],
    pub q_unit: &'a [f32],
    pub fine: &'a FinePositionEvidence,
    pub valid: &'a [bool],
}

pub fn classify_fused_positions(input: FusedPositionInput<'_>) -> Result<FusedMemberships>;
```

Validate every buffer length before classification. Return `CoreError::Invalid` naming the mismatched field.

- [ ] **Step 4: Implement weighted fusion**

For each finite source accumulate `(value, weight)` with weights `0.45`, `0.35`, `0.20` and divide by the accumulated weight. Store Float32 NoData only when no source is valid.

```rust
fn weighted_q(qh: f32, qu: f32, qf: f32) -> f32 {
    let mut weighted = 0.0;
    let mut weight = 0.0;
    for (q, w) in [(qh, 0.45), (qu, 0.35), (qf, 0.20)] {
        if q.is_finite() {
            weighted += q * w;
            weight += w;
        }
    }
    if weight > 0.0 { (weighted / weight).clamp(0.0, 1.0) } else { f32::NAN }
}
```

- [ ] **Step 5: Implement corroborated extremes**

Count upper indicators `qh>=0.65`, `qu>=0.70`, `NTPI>=0.50`, and `fine.fine_form` in `Peak|Ridge|Shoulder|Spur`. Count lower indicators `qh<=0.35`, `qu<=0.30`, `NTPI<=-0.50`, and `fine.fine_form` in `Hollow|Footslope|Valley|Pit`. Assign upper only when `q_fused>=0.68`, upper count≥2, and lower count=0. Assign lower only when `q_fused<=0.32`, lower count≥2, and upper count=0. All other cells are middle.

Use continuous memberships for cleanup costs:

```text
upper  = sigmoid((q_fused-0.68)/0.08) * (0.5 + 0.125*upper_count)
lower  = sigmoid((0.32-q_fused)/0.08) * (0.5 + 0.125*lower_count)
middle = exp(-((q_fused-0.50)/0.26)^2) + 0.25*I(conflict or both counts<2)
```

Normalize the three memberships. Confidence is maximum minus second maximum, reduced by 40% when a source is missing.

- [ ] **Step 6: Remove the old single-q classifier**

Delete `classify_slope_positions`; migrate every caller and test to the fused API. Do not keep an alternate legacy entry point.

- [ ] **Step 7: Run and commit**

Run: `cd rust; cargo test --release --test classification`

Expected: all fusion, tie, missing-source, code-domain, and confidence tests pass.

```powershell
git add rust/topo_core/src/slope_position.rs rust/topo_core/tests/classification.rs
git commit -m "fix: require corroborated evidence for extreme slope positions"
```

---

### Task 7: Refine Native Boundaries Without Creating Noise Objects

**Files:**

- Modify: `rust/topo_core/src/postprocess.rs`
- Modify: `rust/topo_core/tests/fine_position.rs`
- Modify: `rust/topo_core/tests/classification.rs`

**Interfaces:**

- Consumes: native `FusedMemberships`, upscaled coarse position/confidence, mountain-unit labels, ridge/valley/basin barriers, native shape.
- Produces: `refine_native_positions(...) -> Result<usize>` and repaired terrain codes.

- [ ] **Step 1: Write red native-object tests**

Assert an 8 m-prominence, 75 m-radius hill changes the coarse classification inside its expected mask; a 1.5 m, 30 m-radius mound does not create an independent patch; refinement cannot cross an upscaled ridge or stream; and upper/lower direct four-neighbour contacts outside barriers are ≤1% of all class boundaries.

- [ ] **Step 2: Run and verify failure**

Run: `cd rust; cargo test --release --test fine_position native_refinement; cargo test --release --test classification upper_lower_contact`

Expected: unresolved `refine_native_positions` or contact-rate assertion failure.

- [ ] **Step 3: Implement candidate refinement**

```rust
pub fn refine_native_positions(
    terrain: &mut [u8], coarse_confidence: &[f32], fused: &FusedMemberships,
    fine: &FinePositionEvidence,
    elevation_m: &[f32], prominence_m: &[f32], unit_id: &[u32],
    barrier: &[bool], valid: &[bool], shape: RasterShape,
) -> Result<usize>;
```

A cell may differ from the upscaled coarse position when `coarse_confidence<0.55`, or when `abs(NTPI)>=0.75` and the fine form has the same direction. Build proposed same-class 8-connected objects inside one unit. Keep a new object only when its area is at least 2500 m², its maximum EDT width is at least 50 m, and its maximum prominence is at least 3 m. Otherwise restore the coarse code.

Change `compose_codes` and `constrained_cleanup` to consume `&FusedMemberships`. Delete imports and signatures using the retired `Memberships` type.

- [ ] **Step 4: Insert middle separators**

Scan each horizontal and vertical valid neighbour pair. When one code is upper (`3|6`) and the other lower (`5|8`) and neither cell is a barrier, change the lower-confidence endpoint to the matching middle code (`4|7`). Iterate until no change or four passes. The hill/mountain zone is taken from the endpoint’s existing code, so this operation cannot cross the 500 m boundary.

```rust
fn middle_code(code: u8) -> u8 {
    match code { 3 | 4 | 5 => 4, 6 | 7 | 8 => 7, _ => code }
}
```

- [ ] **Step 5: Run and commit**

Run: `cd rust; cargo test --release --test fine_position; cargo test --release --test classification`

Expected: fine-feature recall≥90%, noise-object rate≤5%, barrier preservation, and direct-contact gate pass.

```powershell
git add rust/topo_core/src/postprocess.rs rust/topo_core/tests/fine_position.rs rust/topo_core/tests/classification.rs
git commit -m "fix: refine native slope boundaries with minimum feature geometry"
```

---

### Task 8: Make Basin Micro-Relief Adaptive and Object IDs Spatially Connected

**Files:**

- Modify: `rust/topo_core/src/basin.rs`
- Modify: `rust/topo_core/tests/basin_objects.rs`

**Interfaces:**

- Consumes: DEM, valid mask, `SlopeGeometry`, `ScalePyramid`, `SlopeUnits` barriers.
- Produces: `AdaptiveMicroRelief`, spatial component labels, `BasinResult.object_id`.

- [ ] **Step 1: Add failing adaptive-radius tests**

Construct adjacent 200 m and 1500 m wide lowlands. Assert the first selects 25 m micro radius, the second selects 75 m, and changing one lowland’s width does not change the other’s micro-relief values.

- [ ] **Step 2: Add failing object-connectivity test**

Create two disconnected candidates with the same `contributing_reach_id`. Assert two object IDs and two object records. Verify each nonzero label is exactly one 8-connected component.

- [ ] **Step 3: Run the red tests**

Run: `cd rust; cargo test --release --test basin_objects adaptive_micro_relief; cargo test --release --test basin_objects object_ids_are_connected`

Expected: current implementation fails because it calculates one global `relief_micro` layer and groups by subcatchment ID.

- [ ] **Step 4: Implement radius-indexed micro relief**

```rust
pub struct AdaptiveMicroRelief {
    pub relief_m: Vec<f32>,
    pub radius_m: Vec<f32>,
}

pub fn adaptive_micro_relief(
    dem: &[f32], valid: &[bool], local_width_m: &[f32], shape: RasterShape,
) -> Result<AdaptiveMicroRelief>;
```

Precompute radii `[25,50,75,100] m` sequentially. For each cell choose the nearest layer to `clip(0.05*L,25,100)`. Delete the `if relief_micro.is_empty()` branch from the candidate loop.

- [ ] **Step 5: Replace object grouping with constrained connectivity**

Build a bridge mask independently for each branch. Apply closing radius `clip(0.03*local_width,25,100) m` only when the path stays off ridge barriers and inside the same contributing reach. Then run 8-connected labelling. Store the resulting label raster as `BasinResult.object_id: Vec<u32>`.

Do not use a hash map keyed only by `subcatchment_id` or `contributing_reach_id`. Those IDs constrain bridging but never define object identity.

- [ ] **Step 6: Run and commit**

Run: `cd rust; cargo test --release --test basin_objects adaptive_micro_relief object_ids_are_connected`

Expected: both radius selection and one-label/one-component tests pass.

```powershell
git add rust/topo_core/src/basin.rs rust/topo_core/tests/basin_objects.rs
git commit -m "fix: build basin objects from adaptive connected candidates"
```

---

### Task 9: Implement Closed-Basin and Open-Wide-Valley Branches

**Files:**

- Modify: `rust/topo_core/src/basin.rs`
- Modify: `rust/topo_core/tests/basin_objects.rs`

**Interfaces:**

- Consumes: coarse `q_fused`, adaptive micro relief, native-slope P90 aggregated to coarse cells, HAND, stream distance, multiscale DEV/H, flow direction, connected labels.
- Produces: branch masks, `BasinObject.branch`, rejection flags, accepted/reconstructed mask.

- [ ] **Step 1: Write branch-specific red tests**

Assert: a closed circular basin is accepted by the closed branch; an open valley with two raised sides and a downstream outlet is accepted without 60% ring enclosure; a narrow V-valley is rejected for width; a flat upland is rejected for HAND/negative-position failure; a disconnected pair remains two objects.

- [ ] **Step 2: Run and verify failure**

Run: `cd rust; cargo test --release --test basin_objects branch_acceptance`

Expected: missing branch/rejection fields or open-valley rejection.

- [ ] **Step 3: Add explicit branch and rejection types**

```rust
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BasinBranch { Closed, OpenValley }

pub const REJECT_AREA: u16 = 1 << 0;
pub const REJECT_WIDTH: u16 = 1 << 1;
pub const REJECT_INNER_RELIEF: u16 = 1 << 2;
pub const REJECT_ENCLOSURE: u16 = 1 << 3;
pub const REJECT_HYDROLOGY: u16 = 1 << 4;
pub const REJECT_PERSISTENCE: u16 = 1 << 5;
pub const REJECT_NO_CORE: u16 = 1 << 6;

pub struct BasinObject {
    // retain current measurements
    pub branch: BasinBranch,
    pub rejection_flags: u16,
    pub accepted: bool,
}
```

Replace the basin entry point with this exact signature:

```rust
pub fn detect_basins(
    dem: &[f32], valid: &[bool], shape: RasterShape,
    hydro: &HydroModel, units: &SlopeUnits, geometry: &SlopeGeometry,
    pyramid: &ScalePyramid, q_fused_coarse: &[f32],
    native_slope_p90_coarse: &[f32], cfg: &BasinConfig,
) -> Result<BasinResult>;
```

Extend `BasinResult` with `closed_candidate`, `open_valley_candidate`, and `object_id`, each aligned to `shape`.

Add the native boundary entry point:

```rust
pub fn reconstruct_basin_native(
    coarse: &BasinResult, coarse_shape: RasterShape,
    q_fused: &[f32], fine: &FinePositionEvidence,
    ridge_native: &[bool], valid: &[bool], native_shape: RasterShape,
) -> Result<Vec<bool>>;
```

Upsample accepted coarse cores and their same-branch candidate components. Reconstruct only through native cells satisfying `q_fused<0.45`, the branch’s fine slope/NTPI condition, and no ridge barrier. The returned native mask is the one consumed by final code composition.

An object is accepted only when `rejection_flags == 0`.

- [ ] **Step 4: Implement closed candidates**

Require subclass slope limit, `q_fused<0.45`, micro-relief threshold, closed-region or negative multiscale position, and `DEV_2000 <= -max(8,0.08*H_2000)`. Closed objects pass enclosure when either at least 60% of 16 radial profiles reach `max(10,0.05*H*)` or the hydrological closed-depression flag is true.

- [ ] **Step 5: Implement open-valley candidates**

Use reach-constrained stream distance and require:

```text
distance_to_stream <= clip(0.15*L,100,500) m
HAND <= clip(0.015*H*+2,3,10) m
slope <= subclass limit
micro_relief <= clip(0.025*H*+3,4,12) m
q_fused < 0.45
```

Find the local flow direction from `flow_to`. Sample profiles perpendicular to that direction on both sides up to `clip(0.15*L,150,500) m`; both sides must rise by `max(10,0.05*H*)`. Confirm an outlet by following `flow_to` until elevation decreases outside the object or reaches the raster edge.

- [ ] **Step 6: Apply corrected object thresholds**

For both branches use:

```text
Wmin = clip(0.08*median(L),100,350) m
Amin = max(user_min_area, clip(0.005*median(L)^2,25_000,200_000)) m²
Hinner = clip(0.08*median(H*),10,30) m
```

Set every failed criterion’s flag rather than returning at the first failure. Reconstruct from the accepted width core through the complete same-branch candidate component. Never reconstruct into the other branch or across a ridge.

- [ ] **Step 7: Run and commit**

Run: `cd rust; cargo test --release --test basin_objects`

Expected: closed/open acceptance, narrow/upland rejection, full-boundary recovery, parameter monotonicity, and connected-object tests pass.

```powershell
git add rust/topo_core/src/basin.rs rust/topo_core/tests/basin_objects.rs
git commit -m "fix: distinguish closed basins from open wide valleys"
```

---

### Task 10: Integrate Native Fusion and Auditable Diagnostics

**Files:**

- Modify: `rust/topo_core/src/pipeline.rs`
- Modify: `rust/topo_core/src/geotiff.rs`
- Modify: `rust/topo_core/examples/run_validation.rs`
- Modify: `rust/topo_core/tests/end_state.rs`

**Interfaces:**

- Consumes: Tasks 2–9 production products.
- Produces: formal 5 m terrain output, expanded diagnostics, detailed basin report.

- [ ] **Step 1: Add an integration test for the new stage order**

Run the compound terrain through `run_arrays_for_test`. Assert diagnostics contain nonzero reach IDs, at least two mountain units, finite `q_hydro/q_unit/q_fused`, fine NTPI, no code 2, and a distinct class response over the 75 m hill but not the 30 m mound.

- [ ] **Step 2: Run and verify failure**

Run: `cd rust; cargo test --release --test end_state native_fusion_pipeline`

Expected: missing diagnostic fields.

- [ ] **Step 3: Correct array preparation and interpolation defects**

`run_arrays` must consume its `valid` argument instead of discarding `_valid`. Add `prepare_values_with_valid` or pass the supplied mask into `prepare_values`. Fix bilinear interpolation to the exact formula:

```rust
*out = v00 * (1.0 - fx) * (1.0 - fy)
    + v01 * fx * (1.0 - fy)
    + v10 * (1.0 - fx) * fy
    + v11 * fx * fy;
```

Replace `% sw/% sh` in categorical upsampling with `.min(sw-1)/.min(sh-1)` clamping.

- [ ] **Step 4: Integrate the corrected stage order**

Use this order:

1. prepare native DEM and valid mask;
2. build coarse hydrology and reach network;
3. build scale pyramid and standard geomorphons;
4. build reach-based ridges and hydrological units;
5. build adaptive peak watershed and final slope units;
6. compute coarse `q_hydro/q_unit` and upsample both continuously;
7. compute native NTPI/fine form and fused memberships;
8. aggregate native `q_fused` by mean and native slope by P90 to the coarse grid, detect closed/open basin objects, then reconstruct accepted masks on the native candidate grid;
9. compose native codes with the reconstructed native basin mask, apply minimum object rules and middle separators;
10. write formal/diagnostic products and detailed report.

Do not classify on the coarse grid and nearest-neighbour-expand the final code. Only continuous evidence and barriers are upsampled; final code selection happens at native resolution.

- [ ] **Step 5: Expand diagnostics with explicit grids**

Replace the flat diagnostics structure with:

```rust
pub struct CoarseDiagnosticLayers {
    pub hydro_conditioning_depth: Vec<f32>,
    pub stream_level: Vec<u8>,
    pub stream_reach: Vec<u32>,
    pub ridge_mask: Vec<u8>,
    pub slope_unit: Vec<u32>,
    pub adaptive_peak_seed: Vec<u8>,
    pub mountain_unit: Vec<u32>,
    pub adaptive_scale_m: Vec<f32>,
    pub hand_m: Vec<f32>,
    pub q_hydro: Vec<f32>,
    pub q_unit: Vec<f32>,
    pub basin_closed_candidate: Vec<u8>,
    pub basin_open_valley_candidate: Vec<u8>,
    pub basin_object_id: Vec<u32>,
}

pub struct NativeDiagnosticLayers {
    pub normalized_tpi_fine: Vec<f32>,
    pub q_fused: Vec<f32>,
    pub slope_position_native_raw: Vec<u8>,
    pub basin_mask: Vec<u8>,
}

pub struct DiagnosticLayers {
    pub coarse: CoarseDiagnosticLayers,
    pub native: NativeDiagnosticLayers,
}
```

Write coarse fields using `coarse_meta` and native fields using source DEM metadata. Continue writing `relative_position.tif` as the same values as native `q_fused.tif` for the formal product name; do not use it for `q_hydro`.

- [ ] **Step 6: Make the report explain every rejection**

Report reach count, mountain-unit count, maximum/median unit area, upper/lower direct-contact count, branch candidate area, branch object count, accepted count, and one row per basin object:

```text
id branch area_m2 width_max width_p50 inner_relief surround_rise accepted reject=AREA|WIDTH|ENCLOSURE
```

Print `reject=NONE` only for accepted objects. Decode every set flag; do not stop at the first reason.

- [ ] **Step 7: Run integration tests and commit**

Run:

```powershell
cd rust
cargo test --release --test end_state
cargo test --release --test classification
cargo test --release --test basin_objects
```

Expected: native fusion, code contract, feature geometry, basin connectivity, and report assertions pass.

```powershell
git add rust/topo_core/src/pipeline.rs rust/topo_core/src/geotiff.rs rust/topo_core/examples/run_validation.rs rust/topo_core/tests/end_state.rs
git commit -m "feat: integrate native terrain fusion and basin diagnostics"
```

---

### Task 11: Update Validation So Known Failures Block Release

**Files:**

- Modify: `python/build_synthetic_dem.py`
- Modify: `python/validate_terrain_result.py`
- Modify: `python/render_qa_atlas.py`
- Modify: `python/README.md`

**Interfaces:**

- Consumes: formal outputs and expanded diagnostics from Task 10.
- Produces: compound/open-valley scenes, structural metrics, nonzero failure exit, comparison atlas.

- [ ] **Step 1: Add deterministic scenes**

Port the Rust compound mountain formula exactly. Add `open_wide_valley` with 800 m floor, two transverse flanks, and a longitudinal 0.4% outlet. Write expected masks for the 75 m landform, 30 m noise mound, open floor, and narrow V-valley exclusion.

- [ ] **Step 2: Add hard structural metrics**

Calculate:

- fine-landform recall and noise-object false-positive rate;
- upper/lower non-barrier direct-contact rate;
- each basin object label’s connected-component count;
- mountain units violating their local `4*R0` width/`16*R0²` area split rule;
- closed/open branch candidate/object/accept counts;
- existing resolution, noise, rotation, mirror, vertical-shift, parameter, NoData, code-domain, and trace metrics.

Exit nonzero when any hard metric fails. Delete logic that prints a failure but still returns success.

- [ ] **Step 3: Add a real-result comparison atlas**

Render `data/dem.tif` hillshade beside:

- original `output/terrain_position_5m.tif`;
- pre-fix `data/validation_out/dem/terrain_position.tif` when present;
- optimized result;
- `q_hydro`, `q_unit`, fine NTPI, `q_fused`;
- reach, mountain units, basin branches, accepted objects.

Use three fixed zoom windows already used by `python/check_zoom.py`. Old results are visual references only and never enter pass/fail calculations as truth.

- [ ] **Step 4: Run validation scripts**

Run:

```powershell
D:/worker_code/.venvgis/Scripts/python.exe python/build_synthetic_dem.py
cargo run --manifest-path rust/Cargo.toml -p topo_core --example run_validation --release
D:/worker_code/.venvgis/Scripts/python.exe python/validate_terrain_result.py
D:/worker_code/.venvgis/Scripts/python.exe python/render_qa_atlas.py
```

Expected: scripts exit 0 only when fine recall≥90%, noise false positives≤5%, direct contacts≤1%, basin labels are connected, 10 m agreement≥85%, 0.5 m-noise agreement≥90%, and trace monotonicity≥95%.

- [ ] **Step 5: Commit**

```powershell
git add python/build_synthetic_dem.py python/validate_terrain_result.py python/render_qa_atlas.py python/README.md
git commit -m "test: enforce fine terrain and basin release gates"
```

---

### Task 12: Update Desktop Diagnostics and Remove Stale Explanations

**Files:**

- Modify: `rust/topo_app/src/main.rs`
- Modify: `README.md`
- Modify after measured validation: `docs/RELEASE_NOTES-v0.0.1.md`

**Interfaces:**

- Consumes: Task 10 filenames and report semantics.
- Produces: diagnostic previews and accurate documentation; no new basic user parameters.

- [ ] **Step 1: Add UI mapping tests**

Assert selectors resolve `stream_reach.tif`, `mountain_unit.tif`, `normalized_tpi_fine.tif`, `q_fused.tif`, both basin candidates, and `basin_object_id.tif`. Assert help text says hydrology is DEM-derived and code 2 is reserved.

- [ ] **Step 2: Remove stale fixed-window content**

Delete the current help cards that describe HAND quantile cuts, six-level fixed slope positions, external river-buffer logic, separate code-2 wide valleys, or fixed basin smoothing. Replace with the three-source fusion and dual basin branches.

- [ ] **Step 3: Add diagnostic preview entries**

Keep the basic parameter panel unchanged. Add new layer selector entries under diagnostics with categorical rendering for reach/unit/object IDs and diverging continuous rendering for NTPI/q fields.

- [ ] **Step 4: Update release notes from measured results only**

Remove the statement that failing monotonic scenes are an acceptable known limitation. Record the final test counts, real DEM distribution, basin branch/object counts, direct-contact rate, fine-feature recall, noise false positives, memory, runtime, and atlas path only after these values have been measured.

- [ ] **Step 5: Run and commit**

Run: `cd rust; cargo test -p topo_app --release`

Expected: UI mapping/help tests pass.

```powershell
git add rust/topo_app/src/main.rs README.md docs/RELEASE_NOTES-v0.0.1.md
git commit -m "docs: explain fused terrain and dual basin diagnostics"
```

---

### Task 13: Run Real DEM Acceptance and the Mandatory Release Workflow

**Files:**

- Modify only when a failing regression identifies an owning module.
- Replace: `dist/TerraPos-v0.0.1-win64.zip`
- Create temporarily, then remove: `TerraPos-v0.0.1-win64/`

**Interfaces:**

- Consumes: all implementation and validation tasks.
- Produces: verified main branch and updated `TerraPos-v0.0.1` Release asset.

- [ ] **Step 1: Run the optimized real DEM**

Use Standard precision and default parameters. Confirm no unit violates its adaptive split limit, non-barrier upper/lower direct contacts≤1%, all basin object IDs are connected, and every rejected basin lists explicit reasons. Inspect full extent and the three fixed zoom windows. Do not approve the run from class percentages alone.

- [ ] **Step 2: Run the complete hard validation suite**

Run the four commands from Task 11. If any metric fails, return to its owning task, add a reproducing regression, fix it, and repeat. Do not continue to packaging while a hard metric fails.

- [ ] **Step 3: Run the mandatory Rust quality gate**

```powershell
cd rust
cargo test --release
cargo clippy --release
cargo build --release
cargo run -p topo_core --example run_sample --release
```

Expected: all tests pass, clippy has zero warnings, release build succeeds, and sample smoke has code 2 zero plus nondegenerate upper/middle/lower classes.

- [ ] **Step 4: Rebuild the portable package**

Verify the resolved temporary path is exactly `E:\zcode_worker\Topographic\TerraPos-v0.0.1-win64`. Include only `TerraPos.exe`, `README.txt`, and `RELEASE_NOTES.txt`; do not include `sample/` or generated validation rasters. Compress with the project-required PowerShell `Compress-Archive` command and verify entries, executable size, and SHA-256 before removing the temporary directory.

- [ ] **Step 5: Review, commit, push, and replace Release asset**

```powershell
git status --short
git diff --check
git add -A
git commit -m "release: optimize fine terrain and basin classification v0.0.1"
git push origin main
gh release upload TerraPos-v0.0.1 dist/TerraPos-v0.0.1-win64.zip --clobber
gh release edit TerraPos-v0.0.1 --draft=false
gh release view TerraPos-v0.0.1
git log origin/main -1 --oneline
```

If task commits already contain every tracked change, do not create an empty final commit. The Release must remain version `v0.0.1`, be public (`draft=false`), and contain the newly verified archive.

---

## Final Acceptance Checklist

- [ ] One DEM is the only runtime input.
- [ ] A dendritic connected stream tree is split into deterministic reaches.
- [ ] Reach contributing areas create meaningful divide evidence.
- [ ] Oversized hydrological units are split by adaptive peak watersheds.
- [ ] A 50–100 m, ≥3 m-prominence landform is retained; sub-50 m noise does not become an independent unit.
- [ ] `q_hydro`, `q_unit`, fine NTPI, and `q_fused` are separately inspectable.
- [ ] Upper/lower extremes require at least two agreeing evidence sources.
- [ ] Non-barrier upper/lower direct contacts are at most 1% of class boundaries.
- [ ] Final class selection occurs at native resolution rather than nearest-neighbour enlargement of coarse codes.
- [ ] Basin micro-relief radius changes with local width.
- [ ] Basin IDs are spatially connected objects, not subcatchment groups.
- [ ] Closed basins and open wide valleys use distinct enclosure logic and both map to code 1.
- [ ] Basin cores are used only for acceptance and reconstruct complete candidate floors.
- [ ] Reports explain every rejected basin criterion.
- [ ] NoData and code contracts pass; code 2 count is zero.
- [ ] Fine-feature recall≥90%, noise false positives≤5%, 10 m agreement≥85%, 0.5 m-noise agreement≥90%, and valid trace monotonicity≥95%.
- [ ] Peak memory≤6 GiB, no tile seams, all Rust/Python/UI gates pass.
- [ ] Packaging, push, and Release replacement occur only after every hard gate passes.

## Execution Notes for the Implementing Agent

- Execute Tasks 1–13 in order. Do not start basin threshold tuning before reach and mountain-unit geometry pass their tests.
- Read the three original sources named in the design before Tasks 3, 5, and 9; reuse their terrain semantics, not their external-data or fixed-window implementation.
- Every failure must be reduced to a deterministic test. Never optimize toward desired class-area percentages.
- Preserve unrelated user changes and do not use destructive Git commands.
- Update checkboxes as work completes and include focused test evidence in each task report.
