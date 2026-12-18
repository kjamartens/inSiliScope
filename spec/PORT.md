# Porting the cell field simulation into the insiliscope core and the inSiliScope adapter

> **Keep this file up to date while it exists.** It is the port spec (originally the hand-off between
> webSMLM's `cell_field_sim/` and demoCam_SMLM_MM, both now in this repo). Whenever the core or the
> engine changes in a way that affects anything described here (hash channels, defaults, geometry, dye
> model, function names), update this file in the same commit.
>
> **The JS reference is retired (2026-10-28).** The prototype (`web/prototype/`, generator and imaging twin), the lab
> (`web/lab/`) and the JS-vs-C++ checks (`label_parity`, `scope_parity`, `engine_check`, `js_reference.mjs`) are gone;
> the last full parity run passed on the tree before the cut (commit 2e8bf1a's message). The golden vectors frozen from
> the JS stay (`spec/golden/ref.txt`, was `ref_js.txt`); a deliberate change re-freezes them from the C++
> (`golden.mjs --freeze <isc_parity>`). The model code is C++ only, and the sections below that name a JS twin, the lab
> or a parity check record how each step was ported and checked at the time. Correct it when reality diverges from it
> (a decision changed, a section turned out wrong), and mark finished steps in section 11 (the overall
> milestones are tracked in [PLAN.md](../docs/dev/PLAN.md)). Delete the file only once the port is complete and
> [ALGORITHM.md](ALGORITHM.md) plus `CLAUDE.md` carry everything that is still true.
>
> **Changed by the insiliscope decisions (M0/M1), overriding the text below where they conflict:**
> the geometry lives in `engine/structure/` (`core/` until 2026-12-08; C++17, no MMDevice/GPU/OS dependencies), not in
> `adapter/inSiliScope/Simulation/`; the adapter only calls core through its C ABI
> (`engine/world_abi/include/insiliscope/insiliscope.h`). Every transcendental in core goes through `isc::jsm`
> (V8's fdlibm), not `<cmath>`, which is what makes native/WASM/JS bit-identical (see
> [m0-feasibility.md](../docs/dev/m0-feasibility.md)). Golden vectors live in [golden/](golden/), not
> `tools/cellfield_parity_check/`.

**Audience:** a coding agent working in this repo.
**Goal:** inSiliScope simulates a *field of cells* (cell body, nucleus, microtubules, fluorophores on the
microtubules) that is effectively infinite, plus a **dummy XY stage** so the field-of-view can be moved
over it, with **blinks generated from the actual dye positions** and rendered by the existing PSF/noise
pipeline.

Read `CLAUDE.md` first (property naming convention, the "two draws in one expression" RNG
gotcha, GPU/CPU render paths). Then read the JS source listed in section 1.

---

## 1. Source material (the JS prototype was the reference implementation until 2026-10-28)

Until 2026-10-28 prototype changes were tried in the lab first (`web/lab/`) and ported here in the PR to main, listed in
`PORT_PENDING.md` until then; the imaging path (dyes, kinetics, PSF, render, camera, WideField) had a JS twin too,
`web/prototype/scope/` (2026-10-01), held equal to the C++ by `tests/parity/scope_parity.mjs`. All of it was in
`web/prototype/` (moved there from `web/` in M3, when the viewer switched to WASM; history imported from the webSMLM
repository's `cell_field_sim/`); it is in git history now. The files below are named as they were. The *why* of every algorithm is in [ALGORITHM.md](ALGORITHM.md) (the prototype's
README).

| File | What to port |
|---|---|
| `index.html` `pcg4d`, `hashUnit`, `hashStream` | Address-based RNG. Same primitive as demoCam's `Pcg4d` in `CounterRng.h`. |
| `index.html` `CH`, `rawCandidate`, `cellRadiusAt`, `envelopNucleus`, `cellOutlineLocal`, `nucleusSignedDistLocal` | Per-chunk cell candidate: position, ellipse + angular-harmonic outline (+ the fractal tail, `cellTailAt`, 2026-10-01), nucleus ellipsoid. |
| `index.html` `cytoHeightAt`, `buildCytoHeightGrid` (+ `edt1d`, `cytoGridCrossings`, `cytoCrossFrac`), `sampleCytoHeightGrid`, `buildCytoMesh`, `getCytoGeometry`, `sampleCytoMeshHeight` | Cytoplasm height field: the raw profile relaxed on a Cartesian grid (screened Poisson, nucleus obstacle; was `smoothCytoGrid` on the polar mesh until 2026-10-01). Microtubules are clamped against the *relaxed* height, not the analytic function, so the grid must be ported too. |
| `index.html` `buildCandidateMap`, `relax`, `prune`, `interactionChunks` | Packing (cells are moved apart, never shrunk). **See the viewport-dependence trap in 4.3.** |
| `microtubules.js` `buildMicrotubulesForCell` and everything it calls (`mtGenerateOne`, `mtResolveCollisions`, `mtEnforceMinTurnRadius`, `mtClampIntoCytoplasm`, `buildMtDirectionTable`, ...) | Per-cell 3D microtubule centrelines (`{x,y,z}` µm, cell-local frame). |
| `microtubules.js` `buildMicrotubuleLabelPoints`, `MT_*` constants | Lattice site -> binder tip -> dye. Currently only a windowed debug preview in JS. |
| [ALGORITHM.md](ALGORITHM.md) (was the prototype's `README.md`) | The *why* behind every non-obvious decision (blobbiness area correction, z-as-fraction-of-local-ceiling, over/under-nucleus crossing, turn-radius enforcement). Read it before touching an algorithm; do not "simplify" what it says was fixed on purpose. |

The JS header of `microtubules.js` already states it is written to be reimplemented in C++ (plain scalar
math, named constants). The cell generator in `index.html` is the same in spirit.

---

## 2. Architecture

```
                    SharedStageState (process-wide, no MMDevice dependency)
   XYStage --writes--> x,y target + motion model      zPositionUm (existing)
        (MM::XYStage)                    |                         |
                                         v                         v
  CInSiliScopeCamera live loop / stack worker: per frame ->  stage(x,y) at frame time, z
                                         |
                                         v
      CellFieldSource::EventsForFrame(f, stageXY, fovSize, frameDur, params)
        |  cells (hash by chunk) -> microtubules (per cell, cached) -> dye blocks (per 1 um of MT, cached)
        |  block schedule = every dye's full blink lifetime, sorted by time, pure function of address
        v
   std::vector<sim::BlinkEvent>   (FOV-relative um, zNm, tStart/tEnd in frames)   <-- existing type
        |
        v
   RenderPhotonImage / CollectGpuEmitters / ApplyNoiseChain   (UNCHANGED)
```

Design rules that make this work:

1. **Everything is a pure function of `(seed, address)`.** Cells, microtubules, dyes and their blink
   schedules are never stored in a global array and never depend on draw order, viewport, or
   what was visited before. Caches exist for speed only and can be dropped at any time.
2. **The renderer stays untouched.** The new source emits ordinary `BlinkEvent`s already translated
   into FOV-relative coordinates. `RenderPhotonImage`, the GPU path, camera noise, drift, illumination
   all keep working.
3. **Geometry is C++ in `engine/structure/` (was `core/`), no MMDevice includes**, so it can be tested standalone and compiled to
   WASM for the viewer and webSMLM.

Files: `engine/base/rng.h`, `cells.*`, `packing.*` (M0); `cytomesh.*`, `microtubules.*`, `dyes.*` (lattice
geometry, addressed labels), `world.*` (fixed-block packing, per-cell asset LRU, window queries) (M2);
schedules come with M3. Adapter side: a thin `CellFieldSource` (event query over the C
ABI) and `InSiliScopeXYStage.h/.cpp` in `adapter/inSiliScope/`; add them and core's sources to
`inSiliScope.vcxproj` and `.filters` (the adapter stays MSBuild, core is compiled into it).

---

## 3. RNG and addressing

* `hashUnit(seed, cx, cy, k)` = `((Pcg4d(seed, cx, cy, k).a >> 9) + 0.5) * 2^-23`. Identical to
  `CounterRng::Uniform()` in `CounterRng.h` (same constants). Add a free function
  `HashUnit(uint32_t, uint32_t, uint32_t, uint32_t)`.
* **Integer semantics.** JS does `seed|0`, `cx|0`, `k|0` (int32 wrap) then `Math.imul` (uint32 wrap).
  In C++ take each argument as `int64_t`/`double`, reduce mod 2^32, cast to `uint32_t`. `hashStream`
  computes `k = base * 4096 + ctr`; with `base` up to ~9.5e6 that exceeds 2^32 and **wraps**, so the
  C++ must wrap identically (do the multiply in `uint64_t`, then truncate to `uint32_t`). Negative chunk
  coordinates are normal.
* **Channels.** Copy `CH` (0..44) and the `MT_*` stream bases (`MT_STREAM_BASE = 1000`,
  `MT_RESAMPLE_SPACING = 100000`, label bases) exactly, or the geometry stops matching the JS reference.
  `NUC_LONG (30)` is deliberately retired; leave it unused.
* **Never write two draws from the same sequential stream in one expression.** C++ leaves operand
  evaluation order unspecified (demoCam already hit this with `CombinedShotAndReadNoise`). JS is
  left-to-right, so a line-for-line port can silently diverge. Draw into named locals in the JS order.
* Use `double` everywhere the JS does, and `float` exactly where the JS uses a `Float32Array` (the
  packing radius LUT and collision outline are Float32 in JS; making them double changes layouts).
* Use `isc::jsm::sin/cos/atan/atan2/exp/log/hypot`, never `<cmath>`, for anything the JS computes
  with `Math.*`. JS `Math.pow` is the host's `std::pow` (V8 >= 13 `--use-std-math-pow`; V8 12 used
  fdlibm), so it has no bit-exact counterpart; expect "near" wherever the JS uses it (cytoplasm mesh
  ring spacing) on a libm other than the one Node was built with.

**Golden vectors** ([golden/](golden/), `tests/parity/`). `tests/parity/js_reference.mjs` evaluated the
generator half of `web/prototype/index.html` under Node and dumped RNG addresses (negative `cx,cy`, wrapping `k`),
V8 math samples and 50 packed windows; `golden.mjs --freeze` stored that in `spec/golden/` (since 2026-10-28 the freeze
runs `isc_parity`, the C++, on the same cases: equal to the JS freeze, 35/35 cases), and ctest
`golden_vectors` requires native and WASM output to match it **bit for bit**. Achieved for RNG and
packing (M0). M2 extended them with `cells` cases (cytoplasm mesh, microtubules, lattice sites through
`buildMicrotubuleLabelPoints` with a constant rng): **bit-identical** natively on Linux/glibc against
a Node 24 freeze; WASM (musl `pow`) is `near`, max 1.1e-13 um. The compare accepts mesh/microtubule
lines within 1e-6 um (`--geomtol`); everything else must stay bit-exact. MSVC is expected to be
`near` there too (UCRT `pow`); a near-tie in the collision pass could in principle make it diverge.

---

## 4. Cells, nucleus, cytoplasm

### 4.1 Units and frames
Everything is µm and radians. Cell fields (`semiMajor`, `nucLong`, `height`, ...) are in the cell's
cached **local** frame (origin at the cell centre, before `packRot`). `localToWorld(cell, lx, ly)`
rotates by `packRot` and translates by `cell.x, cell.y`. Microtubules and dyes are generated in the local
frame and mapped to world at the end; `z` is height above the coverslip (0 = floor).

### 4.2 Default parameters (from `index.html`)
Put these in a `CellFieldParams` struct with these defaults; expose only a curated subset as MM
properties (section 9) and keep the rest as constants until asked.

Field: `chunkSize 26`, `jitter 0.8`, `density (occupancy) 0.33`.
Cell: diameter 25-35, elongation (short/long) 0.5-1, `cellBlob 1.75`, `cellRough 0.15` (fractal edge tail, x blob, 0 = off), `cellFractalDim 1.35` (its box-counting dimension, 1-2). The cell height is no longer drawn (2026-10-05): the dome top follows the nucleus.
Nucleus: long axis 8-12, short/long 0.6-1, height 0.2-0.3 x long axis (0.3-0.5 before 2026-10-05), offset 0.1, margin 0.5
(sides and top; 0.6 before), gap below `nucBaseMin/Max` 0.4-0.9; shape (2026-10-05, spec/ALGORITHM.md "Nucleus shape"):
`nucIrregMin/Max` 0.03-0.2, `nucBendMin/Max` 0-0.3, `nucSmooth` 2.5, `nucThickIrreg` 0.1, `nucAsym` 0.5,
`nucWidestMin/Max` 0.2-0.4.
Cytoplasm (defaults "Rounded" since 2026-10-03; were rim 0.1-0.3, mid 1-2, slope caps 1 and 3): rim height 0.2-0.5, edge rise 0.1-0.5, mid height 2-3.5, mid distance 0.1-0.3 x cell radius, `nucMargin` 0.6. `cytoMaxSlope` (default 2 µm/µm, slider 0-3, 0 = off) caps how fast the cytoplasm may rise outside the nucleus dome, and `cytoDomeSlope` (default 4, slider 0-6, 0 = off) separately caps the dome flank over the nucleus (falls from `c.height` to mid height along a smoothstep of reach `1.5·(H-mid)/cytoDomeSlope`, ≥ `nucMargin`). Cytoplasm cap: the edge rise is `Hc(1-exp(-s·dEdge/Hc))` with `Hc = 2·cytoMidHeight` (saturating, so no linear pyramid), the rim→mid ramp is stretched to keep its peak slope ≤ s, and `envelopNucleus(c, margin, cytoSlopeRunout)` pushes the outline out so the nucleus is always ≥ dome reach + `2·mid·ln2/cytoMaxSlope` from the edge. The four `cyto*` per-cell fields are now sampled before `envelopNucleus`. `cytoRelaxUm` (default 1 µm, slider 0-3, 0 = raw profile; replaced `cytoSmoothPasses` on 2026-10-01) is the screened-Poisson relaxation length of the height grid (0.25 µm, `CYTO_GRID_UM`; spec/ALGORITHM.md "Cytoplasm height: relaxation"); `cytoRings` (default 60, slider 4-60) is the drawn mesh's radial ring count; `cytoTheta` (default 256 since 2026-10-01, was 128; slider 32-512) is its angular sample count (and `isc_cell_outline`'s).
Packing: enabled, min gap 1.0, relax iterations 80 (slider to 150), step (damping) 0.55, rotation allowed.
Microtubules: density 0.9 /µm², start decay `mtStartDecayPct` 1.6 % and end decay `mtEndDecayPct` 20 % of the
equivalent diameter, direction concentration `mtDirKappa` 1.5 (these replaced start offset, start XY jitter, end offset
and end direction jitter on 2026-10-05), footprint starts `mtFootprintStartPct` 85 % (2026-12-07; 0 before), wobble turn 0.8, wobble path x1.05, step length 0.05, path smoothing 1.5,
min turn radius 0.15, min separation 0.05, max z slope 5, line width (draw only, skip).

### 4.3 The viewport-dependence trap (do not port this part as-is)
`draw()` builds the candidate map over "visible chunks + margin", runs `relax`/`prune` over *that
window*, and the README admits a cell near the window edge can resolve to a slightly different position
depending on how far the margin extends (the viewer now packs once over the view padded by 2 views each side and reuses that
window until the view leaves it, so positions depend on where the last repack happened). That is fine for a viewer and **wrong for a moving stage**:
panning the FOV away and back must reproduce identical cells.

Do this instead: pack on **fixed, absolutely aligned blocks** (e.g. 8x8 chunks). For a block, build
candidates over the block plus a margin of `interactionChunks(p) + 2`, run `relax`/`prune` (same
iteration counts), and *keep only the cells whose home chunk lies in the block core*. The result then
depends only on the block address. Cells near block borders can differ slightly from what the neighbour
block would have decided for the same pair; accept that (it is deterministic), and log it. Cache per
block. Provide a switch `packing=off` that uses raw jittered positions (exactly reproducible, some
overlaps) for a first milestone.

Keep the safety caps (`CHUNK_CAP`, `PRUNE_ROUNDS`); they exist because a pathological setting hangs.

**Implemented (M2, `engine/structure/world.*`):** blocks of `PACK_BLOCK_CHUNKS = 8`, margin
`InteractionChunks(p) + 2`, `enablePacking = 0` = raw candidates. Measured against one big 80x80-chunk
pack (compared on its central 48x48 chunks, 3 seeds): at the default occupancy 0.33, 88-94% of cells
are bit-identical, the rest moved by at most 2.2 um, and 0-12 of ~730 cells exist in one version only.
At occupancy 0.9 packing is globally chaotic (cells shift by up to ~55 um and ~30% differ in presence),
so there the block result shares little with any big-window pack; it is still deterministic.

### 4.4 Microtubules
Port `buildMicrotubulesForCell` faithfully, including the caches keyed by a signature of the cell shape
and parameters (`mtResultSig`, `mtCellShapeSig`). Key constants: `MT_MAX_PER_CELL 5000`,
`MT_COLLISION_MAX_TOTAL_POINTS 8000` (collision resolution is *skipped* above this; documented, not a
bug), `MT_NUDGE_ROUNDS 5`, `MT_RESAMPLE_ROUNDS 2`. Density is per µm² of the cell footprint.

Additionally store, per microtubule, what the dye stage needs and JS recomputes each time: cumulative
arc length and the **parallel-transport frame** `(T, U, V)` per segment (see
`buildMicrotubuleLabelPoints`). Parallel transport is sequential along the path, so this must be a
per-microtubule table built once, not evaluated per dye.

---

## 5. Fluorophore labels (dyes)

### 5.1 Geometry per lattice site (from `buildMicrotubuleLabelPoints`)
13 protofilaments (`MT_N_PROTOFILAMENTS`), 13_3 lattice: protofilament `k` sits at angle
`phase + k*2*pi/13` and axial offset `(k * 3 * 8 / 13) mod 8` nm, then every 8 nm (`MT_DIMER_NM`).
Surface attachment at radius `MT_RADIUS_NM = 12.5` nm from the axis; binder tip a further
`MT_BINDER_NM = 12` nm radially outward; dye displaced from the tip by a uniform-in-volume distance in
`[MT_LINKER_MIN_NM, MT_LINKER_MAX_NM] = [2, 5]` nm in a uniform direction (`mtDisplaceByLinker`,
originally `displaceByLinker` in webSMLM). Per-microtubule seam phase = `2*pi*hashUnit(seed,cx,cy,8000000+i)`.
That is about **1625 sites per µm of microtubule** at 100% labelling.

### 5.2 Do not materialise the sites
A 30 µm cell at the default density holds millions of sites. A FOV of 13x13 µm covers on the order of
800 µm of microtubule = ~1.3 M sites at 100% labelling. Rules:

* **Hash first, geometry later.** A dye's identity is
  `H1 = Pcg4d(seed ^ DYE_SALT, cx, cy, mtIndex)`, `H2 = Pcg4d(H1.a, k, n, purpose)` with `k` the
  protofilament and `n` the dimer index along the microtubule. Every per-dye draw (labelled?, first
  activation time, blink durations, brightness, linker displacement) is `HashUnit`-style off `H2` with a
  different `purpose`. Decide "labelled" and "ever activates before the horizon" from hashes only, and
  compute the 3D position (frame lookup, linker) **only for dyes that will emit**.
* **Blocks.** The unit of generation and caching is a *block*: one microtubule, 1 µm of arc length
  (~1625 sites). Blocks are addressed `(cx, cy, mtIndex, blockIndex)`.
* **Labelling efficiency** is one hash draw per site. Default the new property to something sparse
  (start at 5-10%; the webSMLM structures use 70% but their site counts are tiny).
* **Implemented (M2, `engine/structure/dyes.*`):** `DYE_SALT = 0x9E3779B9`, `H1 = Pcg4d(seed ^ DYE_SALT, cx, cy,
  mtIndex).a`, per site `Pcg4d(H1, k, n, purpose)` with purposes `LABEL 0` (its `.a` is also the dye
  `id`), `LINK_U 1`, `LINK_PHI 2`, `LINK_R 3`; seam phase on `8000000 + mtIndex` as the JS view. Site
  `(k, n)` sits at `off_k + 8n` nm from the microtubule start and belongs to block
  `floor((off_k + 8n) / 1000)`, so blocks partition the lattice exactly. Param `labelEfficiency`
  (default 0.1). Only 1 um blocks whose midpoint lies within 0.5 um + 29.5 nm of the window are
  decorated. Measured: a 12.8 um FOV beside a default nucleus holds ~390k labelled dyes at 10%
  (~3.9 M sites; every microtubule of the cell starts there), far more than the estimate above.
* The JS preview uses a sequential `hashStream` for labels, so **JS and C++ dye-for-dye positions will
  not match**. The C++ hashing above is normative; only the *statistics* (ring at 12.5 nm, tip at 24.5 nm,
  linker in range, lattice angles/stagger) must agree. If exact match is ever wanted, change the JS to
  the same `H1/H2` scheme and update this file.
* Dyes whose `|z - focus|` lies beyond the PSF kernel's z range must be **culled**, not clamped (the
  existing renderer clamps to the end plane, which would draw a cell's out-of-range dyes as bright
  in-focus-looking blobs). Cull in the query, count them, and log once.

---

## 6. Blinking from dye positions

### 6.1 Per-dye schedule = pure function of the dye's hash
For a labelled dye: first activation `tAct = -ln(U) / activationRatePerSec` (a parameter, section 9; was `* activationMeanSec` until ABI 3); then repeat:
ON for `Exp(onLifetimeSec)`, then bleach with probability `blinkBleachProb`, else dark for
`Exp(offLifetimeSec)` and blink again. Per-blink brightness log-normal with CV `photonCV` (default 0.5 since 2026-10-01), mean 1.
Cap blinks per dye (e.g. 1000) so a tiny `blinkBleachProb` cannot loop forever. Reuse the existing
properties `FluoParam_OnLifetimeSec`, `FluoParam_OffLifetimeSec`, `FluoParam_BlinkBleachProb`,
`FluoParam_PhotonCV`, `FluoParam_PhotonsPerSecond`. This is the same three-state model as
`EmitterModel`'s rich path, but with **persistent identity**: the same dye is the same dye every time
the stage returns.

The whole lifetime is finite (bleaching), so a block's schedule can be generated **once**, for all
time, as a list of `{tOnSec, tOffSec, brightness, dyePosLocal}` sorted by `tOn`, plus `maxOnSec` for the
block. No time windows, no replay. Schedule times are simulated seconds (`frameIndex *
frameDurationSec`, as drift already does), not wall-clock time.

**Implemented (M3, `engine/structure/dyes.*`, `world.*`):** `DyeSchedule(H1, k, n, Kinetics)`, draws
`Unit(Pcg4d(H1, k, n, ch).a)` with `ch = ACT (4)` for the first activation and
`SCHED0 (16) + 8*j + {ON 0, BRIGHT1 1, BRIGHT2 2, BLEACH 3, OFF 4}` for blink `j` (Box-Muller for the
log-normal; `bleachProb` clamped to [0.01, 1] as `EmitterModel`; at most `DYE_MAX_BLINKS = 1000`). The
schedule is keyed by the dye's full lattice address, not by its 32-bit `id` (ids of ~400k dyes in a FOV
collide). `Kinetics` lives on the `World` (`SetKinetics`, ABI `isc_world_set_kinetics`); changing it
keeps the geometry and dye positions cached and rebuilds only the schedules. Defaults: activation mean
100 s, ON 0.05 s, dark 1 s, bleach 1, CV 0. Dye blocks (world positions, then events by `tOn` with
`maxOn`) are cached in an LRU bounded by dye count (2 M by default; `isc_world_set_dye_cache`, ABI 4:
the adapter keeps 16 M, the whole z column of its FOV and a few um around it). Eviction runs at the end
of a query and never drops a block that query used, so a moved window builds only the blocks it did not
have. `isc_world_prefetch` (ABI 4) fills the caches for a region within a time budget; the adapter's
live mode spends the wait before each frame on the FOV's z column plus 3 um in x/y. Persistent sites'
blink ranges are extended ahead of time at a per-block point of their last bin, so the blocks of a
window do not all rebuild on the frame entering a new bin; a query's first build of a block reaches only
one bin ahead (a jump or a kinetics change builds what it shows now, the extensions the rest). Checked in
`world_checks` (`KineticsStats`: Exp means, geometric blink count, log-normal mean/CV, time order).

**Threads (2026-09-28, `engine/base/WorldPool.*`):** the world's independent per-item work runs on
`ParallelFor` (up to 16 threads, made per call; serial in WASM, nested, or while another world's
`ParallelFor` runs): missing packing blocks, missing cells' assets (geometry + microtubules), and per
cell the new dye blocks, then their schedules and persistent covers. Each item is a pure function of its
address writing only its own block, and the query then reads the blocks serially in the old order, so
the events -- and their order, which the renderer sums in -- are those of one thread (`world_checks`
`Threads`: 8 threads = 1 thread, events byte for byte in order and the same build counts). With the
loop-invariant `exp(-m)` of the persistent-bin Poisson draw and the per-protofilament `cos/sin` and
linker `pow` hoisted (same operands, same bits): a 1000-frame 128 px stack query 2.1 -> 0.35 s,
a 40 um stage jump 5.2 -> 1.2 s (4 cores).

**Worker pool and parallel generation (2026-10-04, output bit-identical):** `ParallelFor` runs on a
process-wide pool of sleeping workers (`WorkerPool`; `AcquireWorkerPool` hands every `World` the one pool
through a static `weak_ptr`, joined when the last world is freed, so a host DLL can still unload; the
`World` query methods install it with a `PoolScope`, and without one `ParallelFor` spawns per call as
before). Parallel now, each item a pure function of its address consumed in the serial order: `Relax`'s
displacement loop (Jacobi: items read the iteration's snapshot of poses, `cos/sin(packRot)` and the 16
collision points computed once per cell per iteration instead of per pair), `BuildCandidateMap`, the
microtubules of a cell (one item per microtubule on its own hash stream; the collision pass stays serial),
the mesh node fill. Hoisted (same operands, same bits): the nucleus trig in `EnvelopNucleus`, the cytoplasm
mesh and the microtubule clamp, the outline tail factors (a table per `tailExp`), the dye pose per cell, the
log-normal parameters per schedule call. `CellAssets` builds the microtubules lazily (`isc_cell_mesh` asks
for the geometry only) and keeps per-microtubule 1 um block midpoints (`BlockMid`), which `ForEachDyeBlock`
scans instead of walking arcs; `CellsInRect` hands out pointers; `dyeIndex_` is a hash map.
`isc_core_bench` (native, 12 threads): packing block 88 -> 19 ms, cold cells 207 -> 78 ms, a cell's
microtubules 232 -> 19 ms, cold dyes 225 -> 48 ms, steady events 0.9 -> 0.1 ms per frame; `tools/bench_core.mjs`
(WASM, serial): packing 741 -> 408 ms, assets 538 -> 286 ms, cold dyes 110 -> 67 ms.

### 6.2 Query, per frame
```
std::vector<BlinkEvent> CellFieldSource::EventsForFrame(long f, StagePose pose, double fovWUm, double fovHUm,
                                                        double frameDurSec, const ...& params);
```
1. World rectangle = FOV centred on `pose` (x,y) expanded by a PSF margin (`>= 3 * kernel half-width`
   is plenty; ~2 µm).
2. Enumerate cells/blocks intersecting it (cell footprint bounding circle `rOuter` first, then per
   microtubule bounding box, then per 1 µm block centre). Generate/fetch cached blocks.
3. With `tNow = f * frameDurSec` (simulated time, 6.1), binary-search each block's sorted schedule for
   `tOn` in `(tNow - maxOnSec, tNow + frameDurSec)`; keep events with `tOff > tNow`.
4. For each hit emit a `BlinkEvent`:
   * `xUm = xWorld - (pose.x - fovW/2)`, `yUm = yWorld - (pose.y - fovH/2)`  (FOV top-left origin, as
     every existing pattern uses; the renderer then adds drift),
   * `zNm = (zWorld - focusHeightUm) * 1000`  (the Z stage still adds `globalZOffsetUm` in the renderer),
   * `tStart = f + (tOn - tNow)/frameDurSec`, `tEnd = f + (tOff - tNow)/frameDurSec`,
   * `brightness` from the schedule.
   Because the FOV moves between frames, **emit a fresh event per frame with that frame's translation**;
   never keep one event across frames. The renderer's frame-overlap weighting then still works because
   `tStart/tEnd` keep their original meaning.
5. Cull events outside the FOV + margin and beyond the kernel z range (section 5.2).

**Implemented (M3):** step 1-3 and the z/xy cull are core's `World::EventsInWindow(rect, zMin, zMax, t0,
t1)` / `isc_events_in_window` (stride 7: x, y, z, tOn, tOff, brightness, id; world um and simulated
seconds); step 4 (translation into a `BlinkEvent`) is the adapter's. `world_checks` (`EventQuery`):
equal to brute force over `SitesInWindow` + `DyeSchedule`, union of per-frame queries = one multi-frame
query, identical after a 1 mm excursion, a kinetics round trip, dropped caches and tiny caches.
Measured on a 12.8 um FOV beside a nucleus (+2 um margin, z 0.5-3 um, ~210k dyes, ~1950 blinks per
30 ms frame at activation mean 30 s): first query ~100 ms native, steady state ~3 ms/frame native,
~6 ms WASM.

Cost budget: a rendered frame should touch a few thousand blocks and emit hundreds of events. Profile
the first-visit block generation separately from the steady state; the steady state must not
regenerate anything. Cache blocks in an LRU (bounded, like `MT_RESULT_CACHE_MAX`), and generate the
blocks of the next FOV-edge ring ahead of need if first-visit latency shows up in live mode.

---

## 7. Dummy XY stage

### 7.1 Shared state (`Simulation/SharedStageState.h`)
Keep `std::atomic<double> zPositionUm` untouched. Add an XY motion model behind a `std::mutex`:
committed position, target, `moveStart` (`std::chrono::steady_clock`), `speedUmPerSec`, `settleSec`.
Provide, all MMDevice-free:

* `void SetXyTarget(double x, double y)` (starts a move from the *current interpolated* position),
* `void PositionXyAt(steady_clock::time_point now, double& x, double& y)` (constant-velocity linear
  interpolation, clamped at the target),
* `bool XyBusy(now)` (true until arrival + settle),
* `void SetXyOrigin`/limits as plain fields.

The camera samples `PositionXyAt(now)` **once per produced frame** (live) and uses the pose at that
frame. Motion blur during the exposure is ignored on purpose; note it in the docs.

### 7.2 MM device `XYStage`
Derive from `CXYStageBase<XYStage>` (`DeviceBase.h`). It is in `third_party/mmCoreAndDevices`.
**Implement every pure virtual it declares**: an abstract class fails at the `new XYStage()` in
`InSiliScopeModule.cpp`, not in the stage's own files (same trap already recorded for
`IsStageSequenceable`). At minimum: `Initialize/Shutdown/GetName`, `Busy` (return
`XyBusy(now)` so MM waits for the move), `SetPositionSteps/GetPositionSteps`, `SetPositionUm/GetPositionUm`
(the base provides the step-based defaults; overriding the Um versions directly and using a step size
of 0.1 µm is simplest), `SetRelativePositionUm`, `Home` (0,0), `Stop`, `SetOrigin`, `GetLimitsUm`,
`GetStepLimits`, `GetStepSizeXUm/YUm`, `IsXYStageSequenceable` (false). Register it in
`InitializeModuleData`/`CreateDevice` as `MM::XYStageDevice`, name `"XYStage"`, and add to the
vcxproj/filters.

Properties (group prefix rule from `CLAUDE.md`: no standard keyword applies, so use `General_`):
`General_StageSpeedUmPerSec` (default 5000, i.e. a few mm/s like a real stage), `General_StageSettleMs`
(default 20), `General_StageLimitUm` (default 1e6, the field is effectively unbounded). Add both stage
and camera through the Hardware Configuration Wizard; they communicate only through the singleton, as
the Z stage already does.

### 7.3 Coordinates
The stage position is the **world coordinate of the FOV centre** in µm. World `(0,0)` is the origin of the
cell-field chunk grid. Increasing X moves the FOV to the right over the sample, so features move *left* in
the image; same for Y downward. Real setups vary (camera mirroring/rotation), so add
`General_StageInvertX/Y` (default off) rather than hard-coding a convention. **Drift** (section 16) is applied
once: SR adds it to each event's position, WideField/BrightField shift the frame's image (live WideField moves the
FOV centre, `stage - drift`); never both.

---

## 8. Camera integration

*2026-10-05 (issue 16): the other patterns, `SimType_Pattern`, `EmitterModel` and the haze/out-of-focus
background are gone; the cell field is the only specimen. The text below is the original integration plan.*

* Add `PATTERN_CELL_FIELD = 15` to `SMLMPatternType` and a `SimType_Pattern` value `CellField`. It is
  **not** an `IPatternGenerator` (it does not sample sites per blink); dispatch on
  `CurrentPatternType()` in the two places that produce events:
  `StackGenerationWorker` (instead of `model.GenerateAllEvents`) and `LiveProducerLoop` (instead of
  `liveEmitterModel_.AdvanceOneFrame`). The live loop already reads the Z stage per frame; read the XY
  pose the same way and call `EventsForFrame`. The out-of-focus population (`Background_OutOfFocusRatio`)
  is site-list based; for `CellField` disable it with a one-line log, or later feed it from culled dyes.
* **Live/MDA is the intended mode.** A multi-position MDA moves the XY stage between snaps, which is the
  use case. **Precomputed-stack mode** generates all frames up front, so it can only use one stage pose:
  snapshot the pose at generation start, apply it to every frame, and document that moving the stage
  afterwards does not change the stack (the Z stage behaves the same way today).
* `BuildShapingFields` calls `EmitterModel::SampleSitesForHaze` for the cell-contrast/haze background.
  For `CellField` either return an empty site list (background falls back to flat) or sample the dyes in
  the initial FOV. Check that function before deciding; do not let it dereference a null pattern.
* Any property that changes the field must call `InvalidateStack()` (existing convention) so live mode
  rebuilds; the block/cell caches must key on a signature of the parameters, like `mtResultSig`.
* Set the focus plane: `CellField_FocusHeightUm`-style property (default ~1.5 µm above the coverslip,
  inside the nucleus/cytoplasm range). Cells are 3-6 µm tall, so `PSFParam_PsfZRangeUm` needs to be
  >= ~7 µm to cover them; warn (like the existing structure z-extent warning) if it is not.

---

## 9. MM properties

Follow the group-prefix rule in `CLAUDE.md` and update that file's bullet list. Suggested curated set,
all with the defaults in 4.2:

* `SimType_Pattern` gains `CellField`.
* `SimType_CellFieldChunkSizeUm`, `SimType_CellFieldOccupancy`, `SimType_CellFieldPacking` (On/Off),
  `SimType_CellFieldCellDiameterMinUm/MaxUm`, `SimType_CellFieldMicrotubuleDensityPerUm2`,
  `SimType_CellFieldFocusHeightUm`.
* `General_LabelingEfficiencyPct` (existing; reuse for the dyes, default for this pattern 5-10).
* `FluoParam_...` (existing kinetics) plus `SimType_CellFieldMilliActivationRatePerDyePerSec` (6.1, in
  1e-3/s) and `SimType_CellFieldLabelingPctNonBleaching` (6.3).
* Stage: `General_StageSpeedUmPerSec`, `General_StageSettleMs`, `General_StageInvertX/Y`.

Seed: reuse `SimType_RandomSeed`; derive the cell-field seed as its own XOR-constant stream (like
`structureSeed`), never the arrival/noise stream. Do not add UI beyond properties.

---

## 10. Verification

1. **Parity** (section 3): hashes, cells, one microtubule set against the JS dump.
2. **Determinism**: same seed, stage moved away 1 mm and back, frames identical. Also the
   same after dropping every cache.
3. **Dye statistics** on a straight synthetic microtubule: attachment radius 12.5 nm, tip 24.5 nm, dye
   within `[2,5]` nm of the tip, radial CDF of the linker displacement ~ r^3, per-protofilament angles
   are multiples of 2*pi/13 + phase, axial stagger 3*8/13 nm, count ~ `1625 * length_um * efficiency`.
4. **Kinetics**: blink-count distribution geometric with mean `1/blinkBleachProb`.
5. **Stage**: extend `tools/test_insiliscope.py` (pymmcore-plus): add the XY stage, set positions, assert
   `Busy` transitions, that a `speed` move takes ~`dist/speed`, that a known feature shifts by the
   expected pixels between two snaps, and that position-in-image flips with `StageInvertX`.
6. **Performance**: report first-visit block generation time, steady-state frame time at the default FOV
   (128x128 @ 100 nm), and memory after panning across a 1 mm path.
7. **Visual**: someone must look at it in Micro-Manager Studio; headless checks do not replace that
   (the repo's other features are all marked "not visually verified" for this reason).

---

## 11. Suggested order of work

Mark each done here.

1. [x] Hash + golden-vector tooling; port `rawCandidate`/outline/nucleus; parity test on cells.
       Done in M0/M1, plus packing (`relax`/`prune`/`packMap`), all bit-identical JS/native/WASM.
2. [x] Cytoplasm mesh + microtubules (unpacked cells first); parity test on one microtubule set.
       `engine/structure/cell_cytoplasm.*`, `microtubules.*`; golden `cells` cases m00-m04 (13 cells, 2306
       microtubules incl. collision nudges/resampling) bit-identical native, near 1e-13 WASM.
3. [x] Dyes: block generation, schedule, `EventsForFrame`; static FOV; renders through the existing
       pipeline. First visual check still open (headless only). (Block generation + window query done in M2: `dyes.*`,
       `world.*`, `isc_sites_in_window`; schedules, cached blocks and the event query in M3:
       `DyeSchedule`, `World::EventsInWindow`, `isc_events_in_window`. Adapter `EventsForFrame` open.)
4. [x] Shared XY state + `XYStage` + camera wiring; stage test in `test_insiliscope.py`.
       `SharedStageState` XY motion model, `XYStage.*`, `Simulation/CellFieldSource.*`
       (core C ABI -> `BlinkEvent`s), `CellField` pattern in `StackGenerationWorker` (one query over
       the stack's whole time span, one stage pose) and `LiveProducerLoop` (pose + event query per
       frame, simulated time advancing one frame duration per frame). Checks:
       `tools/test_cellfield_stage.py` (run by `test_insiliscope.py`), passing on the Linux test build
       (`tools/build_adapter_linux.sh`); **MSBuild not yet run** (no Windows in the M3 session).
5. [x] Fixed-block packing (4.3). `engine/structure/world.*`, measured in 4.3; ctest `world_checks`.
6. [ ] Properties, `CLAUDE.md` update, performance pass, docs. (Properties + `CLAUDE.md` done in
       M3; see "M3 deviations" below. Performance numbers of 10.6 only for the core so far.)

**M3 deviations from sections 7-9 (deliberate):**
* No `General_StageInvertX/Y`: every MM XY stage already has `TransposeMirrorX/Y` (`CXYStageBase`),
  which flips the direction exactly as asked; the test checks it.
* Labelling is `SimType_CellFieldLabelingPctBleaching` + `SimType_CellFieldLabelingPctNonBleaching`
  (defaults 0 and 70 since 2026-09-25; were 10 and 0), not `General_LabelingEfficiencyPct`. 70% of a
  cell field is ~2 M dyes in the adapter's query window: fine since the dye cache keeps a query's
  working set and persistent blinks are cached per bin range (2.4 ms/frame steady, no per-second
  stall; focus and xy moves come from the prefetched cache, section 6.1).
* Drift: the query rect is the FOV shifted *against* the drift (the renderer adds the drift to each
  event), and events stay relative to the undrifted FOV origin; so drift is applied once.
* z: `zNm = (z - SimType_CellFieldFocusHeightUm) * 1000` and the renderer's defocus is
  `zNm/1000 - zStage` (since 2026-09-25; it used to add the stage), so the in-focus world height is
  `focus + zStage`: the Z stage is the focal plane's height above the coverslip (focus offset default
  0, ZStage starts at 0.5 um); dyes beyond `SimType_CellFieldZRangeUm / 2` (default
  7 um, 0 = no limit) of it are culled in the query, for every PSF model. With a diffraction model a
  slab wider than `PSFParam_PsfZRangeUm` (or 0) is logged: those dyes get the kernel's end plane.
* Margin 2 um around the FOV (`kCellFieldMarginUm`); haze sites and the out-of-focus population are
  off for `CellField` (logged).
* Cell-field world seed = `RandomSeed ^ 0x43454C4C` ("CELL"); dye kinetics reuse
  `FluoParam_OnLifetimeSec/OffLifetimeSec/BlinkBleachProb/PhotonCV` plus
  `SimType_CellFieldMilliActivationRatePerDyePerSec` (1e-3/s, default 1.43 with 70% non-bleaching
  sites; was `ActivationRatePerDyePerSec` 0.01/s with 10% bleaching dyes, before that
  `ActivationMeanSec` 100 s).

### 6.3 Non-bleaching sites (ABI 3, 2026-09-25)
Two labelled fractions of the lattice sites, decided by the one LABEL draw `u` per site:
`u < labelEfficiency` is a bleaching dye (6.1), `labelEfficiency <= u < labelEfficiency +
labelNonBleaching` a persistent (DNA-PAINT-like) site, so the bleaching dyes never depend on the
second fraction. Both switch on at `activationRatePerSec` per dark dye. A persistent site never
bleaches: its blinks are a Poisson process of that rate for ever, addressed per 1 s time bin
(`PersistentBlinks`: count, start, ON time Exp(onSec) capped at 20 onSec, brightness from
`Pcg4d(Pcg4d(H1, k, n, PERSIST=5).a, bin, j, purpose)`), so any window is answered without running
from t = 0 and a window equals the union of its slices. Overlapping binding events on one site are
allowed (independent Poisson events; fine while rate x onSec << 1). `world_checks`: constant rate at
0-100 s and 10000 s, ON mean, window slicing, bleaching set unchanged; the adapter test shows
bleaching-only signal collapsing and non-bleaching flat over a 20 s stack.

### 6.4 Z-resolved density per population (ABI 5, 2026-09-27)
`isc_density3d_in_window(w, x0,y0,x1,y1, zMin,zMax, nx,ny,nz, populations, out)`: labelled-dye counts
on an nx x ny x nz grid, `out[(k*ny + iy)*nx + ix]`, plane k spanning `[zMin + k(zMax-zMin)/nz, ...)`,
x/y binned exactly as `isc_density_in_window` (so nz = 1 reproduces it). `populations` is a bitmask,
`ISC_POP_BLEACHING 1 | ISC_POP_PERSISTENT 2` (the `WorldDye::persistent` flag of 6.3). `World::
Density3dInWindow` bins straight from `ForEachDyeBlock` (no copy through `SitesInWindow`), so millions of
cached dyes become voxels with nothing crossing the ABI per dye. Infinite z limits only with nz = 1.
Used by the WideField modality (section 13). `world_checks` (`Density3d`): z-sum = 2D query, bleaching
+ persistent = all per voxel, equals hand-binning `SitesInWindow`, nz = 1 slab = 2D query.

### 6.5 Packed blocks across worlds (ABI 7, 2026-10-04)
`isc_world_pack_block(w, bx, by, out, capRows)` writes the cells of packing block `(bx, by)` (8 x 8 chunks,
`bx = floor(cx / 8)`) as `ISC_CELL_STRIDE` rows in `isc_cells_in_window`'s layout -- the whole block, cx-major
then cy, the count returned with the usual cap convention. `isc_world_set_block(w, bx, by, rows, n)` installs
such rows in another world of the same seed and parameters: a packed cell is `RawCandidate(seed, cx, cy, p)`
with `x, y, packRot` overwritten (`Relax` changes nothing else, `Prune` only `alive`), so the receiver rebuilds
each cell from its address and takes only the pose from the row. Returns 1 installed, 0 when the block was
already cached, -1 when the rows are not that block's (a chunk outside the block, an order not strictly
increasing in (cx, cy), a non-finite value, a candidate absent at this seed), leaving the world unchanged.
Installed blocks count in `WorldStats::blocksInjected` (not `blocksPacked`) and `DropCaches` drops them like
any cache. The viewer packs each block of its padded window as one job (`block` -> `isc_world_pack_block`) on
whichever worker comes next (the pack worker and the cell workers, nearest the view first, two in flight per
worker), keeps the rows and grows its cell map as they arrive; cell and dye jobs carry the rows of the blocks
they touch and their workers install them instead of packing, so a block is packed once per page, not once
per worker (`web/index.html` `iscEngine.inject`; the `?nw` path
still packs its window in one `pack` job). `world_checks` `BlockInjection`: a world fed another's rows answers cells, mesh,
microtubules, dyes and events byte-identically with `blocksPacked == 0`, still after `DropCaches`; foreign
rows are rejected; the C ABI round trip is checked too (`isc_world_pack_block` -> `isc_world_set_block`).

### 6.6 Packed blocks across runs (ABI 8, 2026-10-04)
`isc_world_set_cache_dir(w, dir)` gives a world a disk store of its packed blocks (`engine/structure/blockstore.*`):
`dir/packed_blocks.bin` holds, per block, five doubles per cell (cx, cy, x, y, packRot -- all that Relax and
Prune produce; the shape is RawCandidate's), under a 64-bit key of `ISC_WORLD_VERSION`, the seed and
`PackingFingerprint(params)` (every parameter except the `mt*` and `label*` ones, which only shape what hangs
off a packed cell -- the viewer's pack key makes the same cut). A block the store has is installed through
the same validation as `isc_world_set_block` (counted in `WorldStats::blocksFromStore`, `blocksPacked`
untouched); a row that fails it is dropped and the block repacked. Blocks packed later are added and the file
rewritten whole (temp file + rename) every 16 new blocks, at `isc_world_flush_cache` and in the world's
destructor; FIFO cap `BLOCK_STORE_MAX` = 4096 blocks (a few MB), one file per directory, so a world of another
key overwrites it ("keep the last one"). `isc_world_version()` returns `ISC_WORLD_VERSION` (the C header), the
date `spec/golden` was last re-frozen: bump it with every change that moves a cell. Nothing under Emscripten: the
viewer keeps the same five numbers per cell in the browser's `localStorage` (one entry, its pack key plus the
module's `ISC_WORLD_VERSION`, at most 3000 blocks) and hands them to its pack job (`inject` before the query). Hosts (CellFieldSettings::cacheDir,
`engine/base/CacheDir.h`): cli `--disk-cache` 0/1/2 (default 1; 2 adds the opt-in PSF kernel file, see
PsfKernelCache.h), MM `General_DiskCache` Off/Cells/CellsAndPsf. `world_checks` `BlockStoreTest`: a second
world of the same key takes every block from the file (same cells, nothing packed), mt*/label* changes keep the
key, a packing parameter changes it, a damaged file is ignored and rewritten.

### 6.7 Nucleus surface (ABI 9, 2026-10-05)
The nucleus is a shaped ellipsoid (spec/ALGORITHM.md "Nucleus shape"; `engine/structure/cell_outline.cpp` `NucShapeInit` and the
`Nuc*` functions, bit-exact with the prototype's `nucShapeInit`/`nucMapLocal`/...). `isc_cell_nucleus_rings(w, cx, cy,
slices, pts, out, cap)` returns its drawing rings (horizontal sections, then a widened base's or top's cap as 4 more
rings, so the surface closes in a point at both ends (2026-10-29); cell-local xyz) for the
viewer's `cell` job, which draws them instead of its ellipsoid (the pack record keeps the plain ellipsoid's numbers for
the fallback). `isc_optical_volume_in_window` takes the asymmetric nucleus chord. `ISC_WORLD_VERSION` 2026-10-05.
MM properties (one indexed handler, `g_CellFieldCoreParam` names the core parameter each sets):
`SimType_CellFieldNucBaseMinUm/MaxUm`, `NucIrregMin/Max`, `NucBendMin/Max`, `NucSmooth`, `NucThickIrreg`, `NucAsym`,
`NucWidestMin/Max`, `MicrotubuleStartDecayPct`, `MicrotubuleEndDecayPct`, `MicrotubuleDirKappa` (the core's defaults,
the viewer's slider ranges). The cli/viewer set every core parameter by name (`p.nucIrregMin=...`).

## 12. Known gaps to keep in mind (not for the first pass)

* Motion blur during an exposure while the stage moves; per-frame stage jitter.
* Dyes beyond the kernel z range are culled, not added as diffuse background haze.
* Packing near block borders can differ slightly from what the neighbouring block would decide.
* Dyes of a microtubule lying on the coverslip can end up a few nm below z = 0 (binder + linker point
  down); the JS does the same. Not clamped.
* Only microtubules carry labels; nucleus/cytoplasm labels (lamin, mitochondria, NUP) do not exist yet
  in the JS either.
* The JS prototype and this port are not validated quantitatively against real SMLM data.

## 13. WideField imaging modality (2026-09-27)

`General_ImagingModality = WideField` (cli/viewer `modality=1`): every labelled dye emits at once,
Code: `engine/imaging/PlaneConvolution*.{h,cpp}` (was `Simulation/WidefieldRender.{h,cpp}` until 2026-12-10; the dye planes `engine/sample/DensityPlanes.*`, the photophysics `engine/photophysics/WidefieldBleach.*`),
`Fft2d`, `Illumination`; `cli/widefield_check.cpp` (ctest `widefield`).

* **Photophysics, physical units.** sigma = ln(10) 1000 eps / N_A (3.8235e-13 eps um^2), k_em = QY sigma
  Phi I, eta = (1 - sqrt(1 - (NA/n)^2)) / 2, surviving fraction exp(-D/B) with D the emitted-photon dose.
  Camera photons per frame: bleaching `nb eta B exp(-D0/B)(1 - exp(-dD/B))` (exact frame integral),
  persistent `np eta dD`. Defaults (eps 270000, QY 0.7, B 5000, Phi 4e8 photons/um^2/s; 1.6e9 until 2026-10-01) give
  t1/2 = 120 s and ~0.45 photons/dye/50 ms frame. B = 0 never bleaches. QE is applied by the noise chain.
* **Illumination** (`IlluminationPattern`): anchored to the objective, peak 1; for now `SquareIllumination`
  over the FOV. WideField reads k_em from it and deposits dose over its whole support. SR still uses
  `FluoParam_IllumProfile`.
* **Dye grid (world-anchored).** Upscaled grid, pitch = pixel / upscale, cell i = world [i pitch, (i+1)
  pitch): the same cells from every stage pose (the dyes bin the same way). It covers the FOV plus the part of a 2 um margin the pattern still excites (none for the square),
  plus one cell for the sub-cell shift; z planes of `zPlaneNm`, world-anchored; slab =
  `SimType_CellFieldZRangeUm` around the focus (0 = [-5, 50] um), applied per focus to the cached planes.
* **Dye tiles** (`DensityTiles`, C1). 64 x 64-cell world tiles holding the whole [-5, 50] um column
  sparsely ((cell, count) per plane and population), filled from `isc_density3d_in_window` (histogram,
  then each population over the occupied planes) and assembled into any rect of that pitch; LRU beyond
  1.5 GB (256 MB WASM). Shared by the stack worker, the live loop and its prefetch worker; keyed by
  (pitch, plane, world version). A cold region still costs the core's world generation (~1.7 s for 26 um
  at the defaults; the live loop's `Prefetch` warms the neighbourhood during the frame slack).
* **PSF planes.** Dye planes go to the two neighbouring PSF planes with linear weights (= a linearly
  z-blended PSF). Diffraction: the `PsfKernelCache` planes, each grid cell the sum of its (os/u)^2
  oversampled cells placed as `SplatPsfKernel` (Nearest) centres them; u must divide the oversampling.
  Gaussian (`PsfModel = Gaussian`, cli `psf-model=0`): planes every 100 nm, sigma from
  `GaussianDefocusSigmaUm` (TODO(human): defocus ignored for now). Radius R capped by `PSFParam_PsfKernelHalfWidthNm` (cli `wf-kernel-um`), kept across focus moves.
* **FFT** (`Fft2d.h`, A3/A4). Real 2D r2c/c2r, sizes 2^a 3^b 5^c (mixed-radix 4/2/3/5 Stockham, batched
  16 rows/columns at a time, rows by the half-length complex trick; every row and column independent, so
  thread-count independent). N per axis = the smallest such size (multiple of 8) with the wrapped part of
  the linear convolution (source + kernel + 4 cells of cloud-in-cell + 1 of shift) missing the FOV cells:
  320 instead of 512 at 256 px.
* **Spectra and caches** (A2, B1). Kernel spectra per PSF plane (computed once per PSF, rect and R);
  plane spectra per (channel, world plane, level), LRU beyond 1 GB (256 MB WASM). A channel is a
  population with its per-column weights: persistent (eta dD) and the bleach basis maps. A focus change
  re-pairs cached plane spectra with kernel spectra (one complex multiply-add per frequency and dye plane,
  rows in parallel, planes in order) and does one inverse FFT per channel: ~10 ms at 256 px instead of a
  full rebuild. `FocusSeries` makes the images of many foci from one cache fill (parallel over foci;
  identical bits to one scene per focus).
* **Focus bands** (B2). A PSF plane may be convolved on a 2x or 4x coarser grid: dyes cloud-in-cell
  binned, the coarse product embedded in the fine spectrum with the coarse cells' phase and the binning's
  transfer function divided out. Only if the kernel energy outside the coarse band plus the binning's
  alias energy (white source; sum_m sinc^4(pi(u+m)) = 1 - 2/3 sin^2(pi u)) is <= 1e-6 of the plane's
  (<= 0.1% rms of its light). Measured on a scalar-diffraction NA 1.4 PSF: even 3 um out of focus keeps
  0.4% (2x) / 1-5% (4x) there -- the defocused disk's sharp rim carries frequencies up to the NA cutoff --
  so with sharp-pupil PSFs (all current models) no plane goes coarse. The mechanism is tested with a
  loosened criterion (160 of 200 planes coarse, 0.24% rms total image error).
* **Sub-cell pose** (C2). The camera sits at a fractional cell offset of the world grid; the image is
  resampled there by a Fourier phase ramp (Nyquist bins: cosine), exact for band-limited images (pitch <=
  lambda / (4 NA), 117 nm at 660 nm / 1.4). A stage move within a cell only redoes the inverse FFTs (~25
  ms at 256 px), one that changes the rect reassembles the dyes from tiles and redoes the spectra. The
  illumination is anchored to the objective, so a whole-cell move lights different dyes: nothing but the
  tiles is reused then.
* **Images and frames** (A1). Per focus the scene holds one real image per channel (FOV cells, shifted);
  a frame is bin(max(0, P + sum_j a_j B_j)) plus the SR background (map x illumination field x fade), then
  `ApplyNoiseChain`. No FFT per frame (0.2 ms at 256 px).
* **Bleach basis** (D2, D3). With the stage and illumination fixed the weights evolve as wb_anchor
  exp(-t dD / B). One basis map per distinct frame dose dD (<= 8; the square has one: the old scalar path),
  else 12 Chebyshev maps wb_anchor T_j(2 dD/dDmax - 1) with coefficients from exp(-tau x). Every frame is
  checked against the basis (1e-5 of the peak weight) and re-anchors when it does not fit, so a frame is
  always the image of its own weights.
* **Stack** = fresh sample (frame f starts at dose f dD), reproducible, never touches the live map; Z read
  per batch of frames; frames rendered in parallel between re-anchors (since 2026-10-04 the cli/viewer
  movie too: each frame's bleach coefficients serially, then a batch of frames in parallel, the frame
  that re-anchors alone; with no bleaching dyes the weights of `Begin` are reused, no `exp` per frame; and
  the cli/viewer keep the scene, PSF and world across movies as BrightField does). **Live** (history: replaced by the exact light history,
  section 23; the unused `BleachField` class was removed on 2026-10-27): `BleachField`, world-anchored dose in
  sparse 256^2 tiles of the grid pitch, deposited over the pattern support after each frame; reset on a world
  change or a pitch change. The producer renders the frame (a weighted sum)
  and hands background, noise and publication to a finisher thread that overlaps the next frame's scene
  work (D4). During a stage move a worker builds the destination's scene (own `CellFieldSource`, shared
  tiles) and the live loop swaps it in on arrival (C3). Frames are never stale: each is the image of its
  own pose, focus and dose.
* **Z sequence** (F2, B4). The `ZStage` is sequenceable (list and linear): positions go to
  `SharedStageState`; while armed, every frame of a camera sequence acquisition takes the next position
  (the TTL a real camera sends), starting at 0 when the acquisition starts; frames rendered before it
  started are skipped; stopping the sequence returns the stage. Live WideField makes the images of all
  positions at once (`FocusSeries`) and adopts them frame by frame; a precomputed stack is (re)made for
  the armed sequence (frame f at position f mod n) when an acquisition starts with a different one. SR
  frames take the positions too.
* **GPU** (E). One source, `engine/gpu/WidefieldGpu.wgsl` (kernels: clear, scatter, radix-2 FFT in
  workgroup memory (n <= 2048), Hermitian split into fp16 plane spectra scaled by 1 / sum|values|, the
  re-pairing MAC, expand with the separable sub-cell phase, crop, and frames with the counter-based
  noise chain). The scene hands a host a `PlaneGpuJob` (GPU mode: power-of-two FFTs, no coarse bands)
  whose plane keys are process-wide unique, so hosts keep plane spectra resident across focus jobs.
  Viewer: `web/wf_gpu.js` on WebGPU (the WASM movie in steps: `isc_wf_begin`/`_job`/getters/
  `_set_images`/`_movie`; any failure or a software adapter falls back to the CPU images). Adapter:
  `Simulation/PlaneGpuD3D11` on Direct3D 11 with HLSL generated from the WGSL by naga
  (`tools/gen_wf_gpu.mjs` -> `WidefieldGpuHlsl.inc`); focus work in live and stack mode, stack frames
  with noise on the GPU; `Create()` rejects software adapters and self-checks against the CPU; a failure
  mid-stream falls back to the CPU (`General_GpuStatus` says which). fp16 spectra cost <= 3e-4 rms of the
  image (measured 2.7e-5 .. 2.5e-4). Checks: ctest `widefield` (the job format through a CPU reference
  host: identical to the scene's own), `tests/web/wf_gpu_check.mjs` (headless
  Chromium; `ISC_CHROME=1` for an adapter), ctest `wf_gpu_d3d11` (Windows) / `tools/wine_wf_gpu_check.sh` (Wine + lavapipe
  + Microsoft's HLSL compiler).
* Limits: drift (section 16) renders on the CPU.

## 14. The PSF in the cli and the viewer (2026-10-01)

`ScopeMovie` (cli and viewer) renders with the adapter's default PSF, `GibsonLanniZernike`, computed by
`engine/imaging/ZernikePsf.cpp` (a C++ port of webSMLM's chirp-Z code, the same as the Java class; no JVM),
through the same memoized `ComputePsfKernelCache`, `RenderPhotonImage(..., &kernel, z)` (SR) and
`KernelPlanePsf` (WideField) as the adapter. Options mirror the `PSFParam_` properties and their
defaults: `psf-model` (0 Gaussian, 3 GibsonLanniZernike; 1/2 need the JVM and are refused),
`psf-zernike-preset` (index or name), `zern.<j>` (one coefficient, waves, replacing the preset's),
`psf-mask`, `psf-mask-modes`, `psf-mask-waist`, `psf-oversampling`, `psf-kernel-half-width-nm` (rounded
and grown by the shared `PsfKernelHalfWidthPx`), `psf-z-range-um`, `psf-z-step-um`, `psf-sample-index`,
`psf-working-distance-um`, `psf-sample-depth-nm`, `psf-interp`; `wavelength-nm`, `na`, `immersion-index`
as before. `ScopePsfRequest` builds the same `PsfGeneratorRequest` as the camera's
`BuildPsfGeneratorRequest`. The SR movie computes the kernel while the cell field is queried (native).
The viewer sends `psf-kernel-half-width-nm=3000` (kernel stack ~75 MB instead of ~400 MB of WASM
memory); a cli run reproduces a viewer movie with that option. Check: ctest `zernike_psf`.

## 15. BrightField imaging modality (2026-10-01, exploration branch)

Spec, model, quality table and the list of missing structures: [BRIGHTFIELD.md](BRIGHTFIELD.md).
- Core ABI 6: `isc_optical_volume_in_window(w, x0,y0,x1,y1, zMin,zMax, nx,ny,nz, sub, out[3*nx*ny*nz])`, channel-major
  cytoplasm / nucleus / microtubule volume fractions (`World::OpticalVolumeInWindow`: cached cell assets, the smoothed
  cytoplasm mesh as the body height field, the nucleus ellipsoid's chord clipped to it, microtubule centrelines
  deposited as tube volume). Read-only: no new hash draws, goldens unchanged. Rows run on `ParallelFor` per cell.
  `World::PrebuildAssets` is factored out of `ForEachDyeBlock` (unchanged behaviour).
- Engine `engine/scope/BrightfieldRender.*`: `BrightfieldScene::Update(src, spec, worldVersion)` (slices, sources,
  pupil, exit spectra), `Image(focusUm)` (cached per focus); `UpdateFromPhase` is the test hook.
- cli/viewer: `modality` 2 / `BrightField`; `bf-quality`, `bf-sources`, `bf-upscale`, `bf-sub`, `bf-slice-um`,
  `bf-margin-um`, `bf-condenser-na`, `bf-wavelength-nm`, `bf-photons-per-px-per-sec`, `bf-aberrations`, `bf-n-medium`,
  `bf-n-cytoplasm`, `bf-n-nucleus`, `bf-n-microtubule`, `bf-absorption-per-um`. The viewer has a quality slider.
- Adapter: `General_ImagingModality` gains `BrightField` (the modality is an int now: 0/1/2), properties
  `General_BrightField{Quality,Sources,Upscaling,GeometrySamples,SliceUm,CondenserNa,WavelengthNm,PhotonsPerPxPerSec,
  Aberrations}` and `SimType_CellField{IndexMedium,IndexCytoplasm,IndexNucleus,IndexMicrotubule,AbsorptionPerUm}`;
  precomputed stacks (`RenderBrightfieldStack`, one image per distinct focus, z sequences) and live mode (scene per
  pose, image per focus). No GPU path, CellField only; drift: section 16.
- [ ] Visual check in Micro-Manager Studio; [ ] MSBuild of the DLL (only the Linux test `.so` was built);
  [ ] waveorder weak-phase comparison; [ ] GPU path; [ ] stage-move prefetch.

**Worker split in the viewer (2026-10-04, output bit-identical).** `BrightfieldScene::Image` is, per source, an
independent propagation and inverse FFT, then a sum over the sources in source order. `BrightfieldMovie`
(ScopeMovie.h) and the WASM exports `isc_bf_begin` / `isc_bf_info` / `isc_bf_phase` / `isc_bf_atten` /
`isc_bf_begin_phase` / `isc_bf_source_image` / `isc_bf_set_sources` / `isc_bf_movie` / `isc_bf_end` let the viewer
spread that work: its movie worker builds the world and the scene with the per-source propagation deferred
(`Update(..., deferSources)`) and hands out the phase screens (`Phase`, `Atten`, slices, zTop, objectZ); every cell
worker builds a scene from those screens alone (`UpdateFromPhase`, no world) and computes its share of the sources
(`SourceImageAt`, a round-robin split); the movie worker takes all sources' images and forms the image exactly as
`Image` does (`SetImageFromSources`: the same float sum in source order), then renders the frames. ctest
`brightfield` checks the three paths bit for bit; `tests/web/bf_split_check.mjs` checks the split movie equals the
single-worker one (Node, the worker protocol on one module per engine).

## 16. Labels, dyes and the light path (issue 16, 2026-10-05)

The JS reference was `web/prototype/scope/` (`dyes.js` labels and schedules, `world.js` queries, `spectra.js`,
`dye_library.js`, `fluorescence.js`, `widefield.js` `meanFieldImage`, `scope_movie.js`; retired 2026-10-28); the C++
matched it number for number (`tests/parity/label_parity.mjs`, `tests/parity/scope_parity.mjs`). Physics: `docs/physics/dyes-and-light-path.md`
and `photophysics.md`; the why: ALGORITHM.md "Labels, dyes and the light path".

**Core, ABI 10** (`engine/structure/dyes.*`, `world.*`, `capi.cpp`). Replaces `isc_world_set_kinetics` and the
`labelEfficiency`/`labelNonBleaching` params (6.1, 6.3 are history for those).

- `isc_world_set_label(w, structure, const double* v, n)`, `ISC_STRUCT_MICROTUBULE` 0. Layout `ISC_LABEL_*` (16
  doubles): density, fluorescent fraction, mode (`ISC_MODE_DSTORM` 0, `PALM` 1, `DNA_PAINT` 2, `WIDEFIELD` 3),
  activation rate /s, on s, off s, bleach probability, photon CV, initial ON s, pre state (0/1), orientation mode
  (Free 0, Fixed 1, Random 2), polar deg, azimuth deg, wobble deg, motion (0 = static), off-target count. Returns -2
  (not implemented) for motion != 0 or off-target > 0, -1 for invalid values.
- Dye channels (`DYE_CH`): FLUOR 6, INIT_ON 7, AUX 8, ORIENT_U 9, ORIENT_PHI 10, MOTION 11 and OFFTARGET 12 reserved.
  Earlier channels unchanged; packing and cells unchanged (`ISC_WORLD_VERSION` stays).
- `isc_events_in_window`: stride 10 = x, y, z, tOn, tOff, brightness, id, structure, state, aux. States
  `ISC_STATE_BLINK` 0, `PRE` 1, `INITIAL_ON` 2, `ALWAYS_ON` 3 (events are blinks, state 0).
- `isc_continuous_in_window(w, x0,y0,x1,y1, zMin,zMax, tMin, out, cap)`: the continuous windows (PALM pre state until
  the first activation with an aux draw, the dSTORM initial ON `[0, Exp(initialOnSec))`, WideField `[0, inf)` with an
  aux draw) still open after `tMin`, stride 10, dye order.
- `isc_sites_in_window`: stride 5 (+ structure). `isc_density3d_in_window(..., structureMask)`.
- Schedules: DNA-PAINT = the persistent bins at `kon x c`; PALM = the blink schedule (+ the pre window); dSTORM = the
  initial ON window then the blink schedule shifted by it; only blinks of `[tLo, 2 tMax)` are kept (`Schedule(b, tLo,
  tMax)`); packed per block (`PackedDye`, `kn = k << 24 | n`).

**Engine** (`adapter/inSiliScope/Simulation/`): `Spectra.*` (spectra on 300-900 nm / 1 nm, cross section, photon flux,
collection efficiency, detection), `LightPath.*` (lasers, dichroic, filter, QE curve from the options or a preset),
`DyeLibrary.*` (dyes, modes, overrides, `MakeEffectiveDye`, `StatePhotophysics`, `LabelPhysics`: rates, the dSTORM
intensity scaling, PALM activation, the imager background; data from `DyeLibraryData.inc`, generated by
`tools/gen_dye_library.mjs`, never hand-edited), `ScopeMovie.*`: `ScopeMovieOptions` = the JS `SCOPE_OPTIONS`
(names lists, dye overrides `<prefix>-dye.<field>` / `dye<N>.<field>`), `FluorescenceMovie` = `fluorescence.js`:
groups per (structure, state) with their own kernel (`KernelWavelengthNm`, 2 nm; memo groups + 1), background x QE at
the filter centre + the imager offset, blinks per group, continuous populations mean-field (`PlaneConvolution`,
`FlatIllumination` over the FOV + 2 x 2 um, unit dose) or per dye (running image), noise at QE 1. Host hooks for the
adapter: `FluorescenceFrameOptions` (z per frame, drift, illumination field, background fade, photons out instead of
ADU), `SimplePlan` (one blink group: the GPU splat; its populations from `Render` with `populationsOnly`), a `PlaneAccelerator` for the mean-field scenes
(D3D11), `SetScopePsfRequestHook` (the JVM models), `ScopeLabelState` (readouts), `PrefetchScope`, and (history,
replaced by the light history's clock map in 2026-10-16, section 23) `DyeClock` (Begin's optional per-region clock: the blinks and per-dye windows are queried per clock region over its bounding box,
keeping the dyes whose position has that clock; a mean-field population goes to the scene's weighted channel with each
grid column's frame-0 mean photons, frame f = that x exp(-lambda f exposure); without a clock: one region at
start-sec, the JS path bit for bit).

**cli / viewer / block**: the options above; viewer module ABI 10 (labels on sites jobs, sites stride 5, the WebGPU
mean-field path per scene, `movie-progress` from the WASM); webSMLM block abiVersion 10 (density-1 label, same
`buildWindow`).

**Adapter** (`ScopeProperties.cpp`; CLAUDE.md lists the properties). *History: the illumination history and its rate
history below were replaced on 2026-10-16 by the exact light history (section 23); the ABI 11 calls stay.* A
`ScopeSpec` from the properties drives `FluorescenceMovie` with the illumination history (`Simulation/IlluminationHistory.*`) as its `DyeClock`: seconds of
light per 0.25 um tile, a place never lit at 0; a stack its duration after rendering; live renders one movie frame per
tick; `General_ImagingModality` = Fluorescence | BrightField.

**Rate history (2026-10-08, core ABI 11).** Each tile also keeps its past as segments of lit time in *epochs*
(`KineticEnv` = the spec's light keys -- `laser-*`, `light-preset`, `ex-filter`, `ex-lo/hi-nm`, `dichroic`,
`dichroic-edge-nm`, `*-imager-nm` -- and dye keys -- the modes, dyes and dye overrides; `ScopeKineticEnv`), interned
per tile in a trie of (parent, tStart, epoch) nodes; `Snapshot(rect, epoch)` interns the node continuing in the frame's
epoch, `ClockRegion` = (T, node), `DyeClock::KeyAt`/`Segments`. `Begin` turns each region's segments into kinetics rows
(`EnvSpec`: the current spec with the epoch's light; the epoch's dye keys only if every structure keeps its dye and
mode, else the current dye under the past light) and sends them with `isc_world_set_kinetics_history(w, rows, nSeg)`
(row = tStart + `ISC_KIN_COUNT` per structure: activation rate, ON, OFF, bleach probability, photon CV, initial ON;
nSeg 0 = none) before the region's queries; populations use survival exp(-sum lambda_i Delta_i), the mean-field
weight rate S (1 - e^{-lambda exp}) / lambda and a walked photon-budget end (`HistBleachEnd`). The core walks the
hazards per segment with the same draws (`engine/photophysics/schedules.cpp` `HazardWalk`; one segment = the old code bit for bit), keeps up to
16 schedules per dye block keyed by the history's fingerprint, and DNA-PAINT bins take the segment of their start. JS
twin: `world.js setKineticsHistory`, `dyes.js`; checks `label_parity.mjs` (HCASES), ctest
`world_checks.kinetics_history`, `tools/test_history.py`. Light counts at the producer when a frame is published if it
lights the sample (the lasers' shutter open, `ScopeSampleIntensityKwCm2` > 0, and a sequence or snap takes it, or
`SampleHolder.TimeWhileIdle` = Running with a hand-opened shutter, `epiExplicit`), else at a snap's take; the lit rect
and its weight follow the drifted pose; the background fade reads the lit clock at the FOV centre. Live per-dye
populations carry their running image across frames (`FluorescenceMovie::CarryRunningImages`, in `MovieCache`): a
frame splats only the dyes whose windows changed (a state that parks a population just under the mean-field limit,
e.g. AF647's initial ON kept by non-exciting light, cost seconds per frame without it); a full build splats on row
bands (bit-identical).

Checks: ctest `world_checks` (label determinism, FLUOR nesting, modes, cache under load, threads), `widefield`
(`MeanFieldVsPerDye`), `label_parity.mjs`, `scope_parity.mjs` (every mode, PALM pre state, several lasers, per dye and
mean field, a Gaussian-spectrum slot dye, `light-preset=auto`, start 0 and 60 s), `engine_check.mjs`,
`tools/test_insiliscope.py` + `test_cellfield_stage.py`, `adapter_pixel_hash.py` (new baselines).

## 17. Sample drift (2026-10-06)

Directed part (added the same day): `DriftSettings` `xySpeedNmPerSec`, `zSpeedNmPerSec` (signed), `xyAngleDeg` (< 0:
random per seed, pixel 2 of frame 0xFFFFFFFF), `angleWanderDeg`, `speedWanderPct`, `wanderTimeSec`; `DriftWalker` steps
the path: velocity at the frame's start (v_xy = V max(0, 1 + w s_xy) along theta0 + alpha phi, v_z = V_z max(0, 1 + w
s_z)), d += v dt + the random-walk step, then the unit-variance OU states (pixel 1 of the frame's stream; started from
the stationary distribution at the walker's first frame) update exactly with a = exp(-dt / tau). With speeds 0 the path
is bit for bit the random walk alone. MM `SimType_DriftXySpeedNmPerSec`, `SimType_DriftZSpeedNmPerSec`,
`SimType_DriftXyAngleDeg`, `SimType_DriftXyAngleWanderDeg`, `SimType_DriftSpeedWanderPct`, `SimType_DriftWanderTimeSec`
(the speeds everyday, the rest advanced); cli/viewer `drift-xy-speed-nm-per-sec`, `drift-z-speed-nm-per-sec`,
`drift-xy-angle-deg`, `drift-xy-angle-wander-deg`, `drift-speed-wander-pct`, `drift-wander-time-sec`. Live mode keeps one
`DriftWalker` (settings may change between frames; the wander state carries on). Since 2026-10-08 it is the sample's
(camera session state): it starts at 0 when the world is made (reset with the illumination history) and continues across
Live/MDA stops and starts; a frame shows the walker's position, then the walker steps (by the frame time while acquiring;
between acquisitions by the wall time since the last frame, at most 10 s, if `SampleHolder.TimeWhileIdle` = Running,
else not). The first sequence on a fresh sample follows the stack's path; `Camera.Test_DriftNm` reports the drift of the
last frame taken. (It used to restart at 0 on every sequence start, `liveDriftRestart_`.) Checks: ctest `drift` (constant velocity
exact, uniform random direction, wander RMS and correlation time, z sign, random walk unchanged), `scope_parity` (SR
directed + wandering), `tools/test_cellfield_stage.py --drift` (its own run; stack: random walk in Fluorescence (an mEGFP WideField
label); live Fluorescence and BrightField sequences = the stack path), the block check.

Bounded swings and the z direction (2026-10-07): `zSpeedNmPerSec` is a magnitude (>= 0), `zDirection` 1 / -1 / 0 (0:
random per seed, `Uniform() < 0.5` = up, the draw after theta0 on pixel 2 of frame 0xFFFFFFFF). The wanders are swings
within bounds: theta = theta0 + alpha S(phi), v_z = u V_z max(0, 1 + w s_z) cos(beta S(psi)), S(x) = erf(x / sqrt 2)
(`DriftSwing`, A&S 7.1.26 in both languages, `abramowitz1964`), psi a fourth OU state on pixel 3 of the frame's stream
(the draws of pixels 1 and 2 unchanged). Defaults alpha (`angleWanderDeg`) 180, beta (`zAngleWanderDeg`) 90 (z between
full speed and still), so the default directed drift wanders; the random walk alone (speeds 0) is unchanged bit for bit.
cli/viewer `drift-z-direction`, `drift-z-angle-wander-deg`. MM: `SampleHolder.DriftZDirection` (Random/Up/Down) and
`DriftZAngleWanderDeg` (Expert), `DriftPreset` (Basic: Off/Low/Medium/High/Extreme = speeds 0/2/5/25/250 nm/s and walks
0/0.4/1/5/50 nm/sqrt s, Custom when a member is set by hand; maxima 1000 nm/s and 200 nm/sqrt s); the shipped configs'
`Drift` group (every tier) sets the preset. Checks: ctest `drift` (swing bounds, RMS A / sqrt 3, correlation after tau
(6/pi) asin(1/2e) = 0.353, z mean cos 2/pi, the 180 deg z swing reverses, z up for half the seeds, `DriftSwing` = erf
within 1.5e-7), `scope_parity` and the block check with a z direction and swing, `test_cellfield_stage.py --drift` (the
preset).

A random walk per axis, xy and z set separately (Cnossen et al., Opt. Express 29, 27961 (2021); Ma et al., Sci. Adv. 10,
eadm7765 (2024); docs/physics/camera.md). Replaces the linear `SimType_DriftNmPerSec` (constant speed, random direction
per seed, SR only), which is removed with `ComputeDriftOffsetPx` / `DriftAngleForSeed`.

- `engine/motion/Drift.{h,cpp}` (the webSMLM block's `driftTrajectory` too, `isc_drift_trajectory`; the shifts in
  `ImageShift.cpp`): `d(0) = 0`, `d(f) = d(f-1) + sqrt(frameSec) x
  (sxy g0, sxy g1, sz g2)`, `g` = `CounterGauss` on `CounterRng(seed ^ 0x44524654 "DRFT", f)`, pixel 0, draws x, y, z in
  that order (`DriftStep`, `DriftTrajectory`). nm, camera axes, +z away from the coverslip; the focal plane is `focus -
  dz`. The JS uses the same pcg4d and Box-Muller: the trajectories agree to the last digit.
- Options: MM `SimType_DriftXyNmPerSqrtSec`, `SimType_DriftZNmPerSqrtSec` (0-1000, default 0, `InvalidateStack`); cli /
  viewer `drift-xy-nm-per-sqrt-sec`, `drift-z-nm-per-sqrt-sec`; the seed is `SimType_RandomSeed` / `seed`. Default 0:
  every output unchanged. `ScopeMovieInfo::driftNm` (x, y, z per frame); the cli writes `<out>.drift.csv`.
- SR: `RenderPhotonImage(..., d/px, ..., zStage - dz)` per frame; the event query is widened by the trajectory's range
  (`CellFieldQueryFor` with the drift bounds; `DriftWidenZCull` grows the z cull window).
- WideField / BrightField (stacks, cli, viewer): the frame is the scene's full-grid image spectrum x a phase ramp
  (`ApplyShiftRamp`, shared with WideField's sub-cell pose; `ShiftedCamera`: inverse, crop, max(0, .), bin). WideField:
  `PlaneConvolution::SetKeepSpectra` keeps each channel's spectrum before the sub-cell shift in `PlaneImages`,
  `PlaneDriftFrames` (`FocusSeries` on the focus grid around each base focus, refreshed when the images change,
  `RenderShiftedImages`); the square and the dye grid margin grow by `ceil(max|dxy| / pixel) + 1` pixels. BrightField:
  `BrightfieldScene::FineSpectrum` (whole-grid intensity, mean of the sources in source order, real FFT),
  `TransmittedDriftFrames`; the grid margin grows by the same amount. z: `DriftFocusGrid`, foci `kDriftFocusStepNm` =
  10 nm apart over the trajectory's z range, linear interpolation of the spectra.
- On issue 16's `FluorescenceMovie` (merged 2026-10-06): `MakeScopeSetup` computes the path and widens the query
  rect and z window (the focus stays); blinks and per-dye windows move per emitter (`SplatUnit`/`RenderPhotonImage`
  with d/px, focal plane `z - dz`; the running image restarts when the drift changes); a mean-field population keeps
  its scene's spectra (no accelerator, no deferred images) and `DriftMeanField` renders each frame from the two
  focus-grid scenes around dz (`PlaneConvolution::Update` at `zRef + z - dz`, the slab follows, the radius kept unless it
  grows), interpolated and shifted (`RenderShiftedImages`); with a host clock the bleach basis is anchored at frame 0's
  weights. The adapter passes the drift as spec options (`AddDriftToSpec`) for stacks and, live, poses each frame's
  spec at `stage - d`, `z - dz`. JS: `fluorescence.js`, `widefield.js` `meanFieldImage(..., marginExtraUm).imagesAt`.
  The WideField modality and its `PlaneDriftFrames` paths below are history (WideField is a label mode now).
- GPU: a drifting WideField sample renders on the CPU (keeps spectra; the adapter skips the D3D11 host, the viewer the
  WebGPU job); a drifting BrightField movie runs on one viewer worker (no source split).
- Live (adapter): the steps of frames since `liveDriftOriginFrame_` are summed (the stack's path; with drift off no
  steps are taken, and switching it on starts from zero there). SR as stacks. WideField and BrightField: the scene stays at
  an anchor pose (`stage - anchor`; rebuilt when the sample moved 1 um from it; illumination/margin + 1 um) and each
  frame is its image shifted by the rest (`PlaneConvolution::RenderFrameShifted`; BrightField: its fine image, foci on
  demand via `TransmittedDriftFrames::Ensure`); the WideField dose goes where the camera-fixed light sits over the moved
  sample. Moving the WideField pose every frame instead re-weighted every dye plane (326 ms vs 74 ms per 50 ms frame).
- webSMLM block: `CellField.driftTrajectory(seed, frames, frameSec, xyNmPerSqrtSec, zNmPerSqrtSec)` -> [{x, y, z}] nm,
  generated from `drift.js` + `rng.js` (no second copy).
- Checks: ctest `drift` (Var d(1 s) = sigma^2 at 10 and 100 ms frames, mean 0, axes uncorrelated; live sum = trajectory
  bit for bit; SR drifting frame = the movie posed at the drifted sample, 100% identical ADU), ctest `widefield`
  (shifted frame = the scene posed at -d, 5e-7; focus grid vs exact focus, 2e-5 rms), ctest `brightfield` (whole-cell
  shift = the posed scene to its margin taper, 2e-3 of the contrast; focus grid 2e-4 of the contrast; a sub-cell posed
  scene differs by ~10% of the contrast through its own geometry sampling, printed only), `scope_parity` (SR, WF, BF
  drift cases).

## 18. Micro-Manager hub and devices (2026-10-06)

The adapter's device layout, tiers and naming are in `spec/MM_DEVICES.md`; this section lists what changed in the
engine (C++ `engine/scope/ScopeMovie.*`, so the cli, the viewer and webSMLM have it too). Every new option's default keeps the earlier output.

- Labels: `specimen` (0 = CellField, `data/specimens.json`), `mode` (the experiment's label mode, for targets whose
  `<prefix>-mode` is -2 Global; -1 = each target's own), `<prefix>-dye` -1 = Typical (`data/dyes/library.json`
  `typicalLabels.<target>.<mode>`), `<prefix>-label-pct` -1 = the typical labelling. New dye Cy3B.
- Excitation (laser clean-up) filters: `ex-filter` (`light_path.json` `excitationFilters`: None, ideal +/-5 nm band
  passes, an ideal quad (`multiband`), FPbase curves of Chroma ZET and Semrock FF01 clean-ups, Custom with `ex-lo-nm` /
  `ex-hi-nm`); each laser line's intensity x the filter's T at the line; light presets carry an `excitationFilter`
  (None). Parity case: the quad clean-up.
- Light from the shutters: `light-epi`, `light-trans` (1 open, 0 closed, -1 from `modality`). Both open: the
  fluorescence photons (its noise chain at QE 1) + the lamp's photons x the camera QE at `bf-wavelength-nm`, then one
  noise chain (`RenderCombinedMovie`, JS `renderCombinedMovie`); none: dark frames. Parity cases: both, both + drift,
  dark.
- The EMCCD ignores `gain-std-pct` / `read-noise-std-pct` (the sCMOS per-pixel spreads), in `MakeScopeSetup`, JS
  `scopeSetup` and the adapter's `SnapshotParams`.
- The adapter: pixel size = `Camera.SensorPixelUm` / (objective x `EmissionPath.EmissionMagnification`, default 0.667),
  written into the spec's `pixel-nm` (the cli/viewer default stays 100); `Renderer.WriteScopeSpecTo` writes the spec
  of the next frame and `insiliscope_cli --spec <file>` reads it (a precomputed MM frame with the GPU off is
  reproduced bit for bit).

## 19. Blink render regimes (2026-10-08)

Blinks render per label and frame splatted (SMLM), binned (approximate SMLM: the same events on a sub-pixel grid, one
FFT convolution per PSF plane) or mean-field (no events: expected ON time x dye density); the why and the numbers are
in spec/ALGORITHM.md "Blink render regimes". C++ and JS written together (no iteration mode).

- Engine (C++ `engine/imaging/BinnedBlinks.*`, `BlinkExpectation.*`, `ScopeMovie.cpp`; JS `binned_blinks.js`,
  `blink_expectation.js`, `fluorescence.js`, `render.js` `frameEmitters`): options `blink-binned-density-per-um2` (12.5),
  `blink-binned-max-emitters` (1e9), `blink-binned-upscale` (2), `blink-mean-field-density-per-um2` (1e9 = off),
  `blink-mean-field-max-emitters` (1e9 = off); the slab is `mean-field-slab-nm`. MM `Renderer.Blink*` (Expert), viewer
  controls next to the mean-field ones (Advanced).
- **Default output changes only where a frame has more than 12.5 ON blinks per um^2 of the FOV** (dense DNA-PAINT, e.g.
  the bench config `sr-dense-128px`); sparse movies are unchanged (ctest `blink_regimes` `DefaultsSparse`).
- Shared per-event arithmetic: `CollectFrameEmitters` (EmitterSplat) / `frameEmitters` (JS) feed the splat, the GPU
  emitters and the binned grid (a bit-identical refactor).
- The adapter's GPU splats only frames where `FluorescenceSimpleGroup::splatFrame[f]`; the binned and mean-field
  frames' blinks come in the `populationsOnly` image (with the illumination field), and `SimplePlan().populations` is
  set when any frame needs that.
- Checks: ctest `blink_regimes` (`cli/blink_regimes_check.cpp`, ~25 s: expectation vs the core's blinks, binned vs
  splat photons and serial = parallel, movie totals, sparse defaults unchanged); `scope_parity` cases binned
  (DNA-PAINT u = 2, dSTORM u = 3 Gaussian) and mean-field (DNA-PAINT, dSTORM from t = 0, DNA-PAINT + drift), all 100 %
  identical ADU.
- `RealFft2d`: per-thread line scratch (`LineScratch`, was a heap allocation per block of lines, serialized across
  threads), `Forward(.., skipZeroRows)`, `FastSize(.., no5)`; bit-identical.

## 20. DNA-origami nanorulers, a second specimen (2026-10-12)

Iteration mode (JS first, `PORT_PENDING.md`, commit a3c27b2), then the port on the same branch `claude/nanorulers`.
The model and its reasons: spec/ALGORITHM.md "DNA-origami nanorulers"; public page `docs/samples/nanorulers/index.md`.

- Registry: `data/specimens.json` specimen 1 `Nanorulers`, target `docking` (prefix `ruler`, structure 1);
  `data/dyes/library.json` `typicalLabels.docking` (ATTO 655 DNA-PAINT, 80 % = incorporation, *estimate*).
- Designs: `data/origami/designs.json` -> `tools/gen_origami_designs.mjs [--check]` -> `engine/structure/origami_designs.inc`,
  `web/origami_designs.js` (viewer panel; and the JS reference's table until 2026-10-28).
- Core (`engine/structure/origami.{h,cpp}` = `origami.js` line for line): params `specimen`, `origamiDesign`, `origamiDensity`
  (1.2 /um^2; 0.3 until 2026-10-12), `origamiMinSpacingNm` (0 = none; 250 until 2026-10-12), `origamiBend` (1), `origamiLpNm` (1500), `origamiStrandsPerSpot` (5),
  `origamiAttachNm` (7), `origamiLinkerNm` (3), `origamiRoll` (0 uniform / 1 fixed), `origamiRollDeg`, `origamiHeights`
  (0); `PackingFingerprint` skips them (CellField block caches stay valid; no block store on a nanoruler world).
  `World` branches on `specimen`: one dye block per molecule, no cells (cell calls return 0 rows), empty optical volume.
  **ABI 12:** `ISC_STRUCT_ORIGAMI_SITES` 1, `ISC_STRUCT_COUNT` 2 (`ISC_KIN_ROW` 13), `ISC_SPECIMEN_*`,
  `isc_origami_in_window` / `_outline` / `_sites` / `_heights`, `isc_origami_design_count` / `_id`.
  `ISC_WORLD_VERSION` unchanged (no cell moved).
- Engine/cli: option `specimen` (0/1 or names); per-target label options from the registry (`mt-*` unchanged, `ruler-*`
  right after `mode`); `origami-*` after `packing` (`ScopeSpecimenParams`); only the mounted specimen's labels render;
  `z` defaults to the strands' height on nanorulers; `light-preset auto` and the camera preset follow the mounted
  targets. `CellFieldSource` / `CellFieldSettings` / `CellFieldQueryFor` were renamed `SampleSource` / `SampleSettings` /
  `SampleQueryFor` (output identical; the older sections of this file keep the old names). `--geometry-json` adds
  `specimen` and `origami` (molecules, bent outlines, with `--geometry-detail 1` every strand).
- Viewer / block: the Sample select, a Nanorulers group (Advanced: bending, Lp, spacing, heights, linker, roll), a label
  group per target (`mv_<prefix>-*`), an `origami` worker job and the rods drawn from above; `params()` adds the
  origami params only for nanorulers. Block: `buildWindow({specimen: 'Nanorulers', params})`, `nRulers`.
- MM: `SampleHolder` positions = the registry's specimens (`MountSpecimen` sets `specimen`; the settings carry the
  origami params only while mounted, so a switch is a new world); device `Nanorulers` (spec/MM_DEVICES.md); per-target
  label rows and couplings (`LoadTargetDye`, camera gain and light preset follow the mounted specimen's target).
- Checks: `world_checks.origami` (with the `origami_bend.py` cross-check, `tests/parity/origami_bend_ref.inc`), golden (4
  origami cases), `label_parity` on two nanoruler worlds, ctest `cli_serve`, `scope_parity`
  nanoruler cases (DNA-PAINT, dSTORM 3D + drift, WideField 100 %, BrightField 99.95 %), `engine_check` nanoruler world,
  `tests/web/viewer_scene.mjs` sample switch, the block check's nanoruler window, `tools/test_specimens.py` (14 s).
- Site spacing and 2D origami (2026-10-13; spec/ALGORITHM.md): param `origamiSpacingNm` (80; clamp 1-10000), option
  `origami-spacing-nm` after `origami-design`, MM `Nanorulers.SpacingNm` (Basic, `OptValues` dropdown 640..5), viewer
  select. Designs schema v2: rod spots `at` in lattice steps + `endNm`; plate `lattice` hex `cells` CCRR. `OrigamiDesign`
  now carries shape, lengthUnits/endNm/widthUnits/widthNm/heightNm and spots (u, v); `OrigamiGeometryOf` (JS
  `origamiGeometry`); `OrigamiMoleculeRoll(d, p, h1)` (flat = 0); `isc_origami_heights` uses heightNm. Design ids
  `Nanoruler` (renamed from `Nanoruler80`; saved MM configs naming it must be re-made) and `TUDelftLogo`. No ABI
  change; golden +3 origami cases (40 nm rod, logo at 20 and 160 nm), existing lines unchanged; `label_parity` and
  `scope_parity` logo rows; `world_checks.origami` spacing/logo checks.
- DNA-PAINT binding kinetics are the target's (2026-10-12): `data/specimens.json` `paint` (k_on, mean bound time;
  `TargetData::paintKonPerMPerSec` / `paintOnSec`), options `<prefix>-paint-kon`, `<prefix>-paint-on-sec` right after
  `<prefix>-imager-nm` (rate-history light keys), `LabelPhysicsOptions::paint*` / `labelPhotophysics` `o.paint*`; the
  dye library's DNA-PAINT modes have only `photonCV` (dye field `kon` removed). Microtubule outputs unchanged (same
  values); the docking strands bind for 0.2885 s (half-time 200 ms). `paint.imagerNm` = the target's default
  `<prefix>-imager-nm` (microtubules 1 nM, docking strands 20 nM; `kDefaultImagerNm` / `DEFAULT_IMAGER_NM` are gone).
- Docs: the Samples nav section (`docs/samples/`: overview, Cell field = the moved world-model and structures pages with
  redirect stubs at the old URLs, Nanorulers), figures `tools/physics_figures/nanorulers.py` (`ruler-shapes`,
  `ruler-wlc`, `ruler-field`; `build_physics_figures.py` now injects into every page of `docs/` and rebases the
  figures' links per page), gallery group Nanorulers.

## 21. Nuclear pore complexes, a second cell-field target (2026-10-12, issue 15)

Iteration mode (JS first, `PORT_PENDING.md`, commits e3d6176, 86faf09, 639f9ae, be91f66), then the port on the same
branch `claude/npc-target` (merged with `claude/nanorulers`). The model and its reasons: spec/ALGORITHM.md "Nuclear pore
complexes" and "Label linkage".

- Registry: `data/specimens.json` CellField target `npcs` (row `NuclearPores`, prefix `npc`, structure 1; the nanorulers'
  `docking` moved to 2); `typicalLabels.npcs` (DNA-PAINT Cy3B 60 %, dSTORM AF647 58 %, PALM mEos3.2 58 %, WideField mEGFP
  100 %, thevathasan2019 / schlichthaerle2019); `data/dyes/light_path.json` `multiTarget` (the multi-band set);
  `linkagePresets` (with `defaults` per target) -> `kLinkagePresets`.
- Core (`engine/structure/cell_pores.{h,cpp}` = the prototype's `nucSurfaceMesh` / `buildNpcsForCell` / `npcAttachmentPoints`; dyes,
  world): params `npcDensity` (8 /um^2; 12 until 2026-10-13), `npcMinDistNm` (180; was 120), `npcRadiusNm` (53.5), `npcRingSepNm` (50),
  `npcCornerSpreadNm` (12), skipped by `PackingFingerprint`; pores built lazily per cell, dye blocks per cell-local 1 um
  cube after the microtubule blocks; `BlockKey` {cx, cy, structure, element, block}. The label linkage at label indices
  16-19. **ABI 13:** `ISC_STRUCT_NPC` 1, `ISC_STRUCT_ORIGAMI_SITES` 2, `ISC_STRUCT_COUNT` 3 (kinetics rows 1 + 6 x 3),
  `ISC_LABEL_BINDER_NM` .. `ISC_LABEL_LINKER_MAX_NM`, `ISC_LABEL_COUNT` 20 (a shorter vector or NaN there = the
  structure's built-in linkage), `isc_cell_npcs` (stride 9: centre, outward normal, e1; cell-local). `ISC_WORLD_VERSION`
  unchanged (no cell moved).
- Engine/cli: per-target label options from the registry for every target (`npc-dye`, `-mode`, `-label-pct`,
  `-imager-nm`, `-orient*`, `-binder`, `-binder-nm`, `-binder-flex-nm`, `-linker-min-nm`, `-linker-max-nm`);
  `npc-density`; the dye choice `None` (last; a target is off when its dye is None, its label-pct 0 or its density 0: no
  dyes, no group, no imager background); `light-preset` default auto = the on targets' presets combined (lasers per line
  max, filters where all agree, else the multi-band set); the PSF preview of the first emitting target.
  `--geometry-json --geometry-detail 1` adds each cell's `npcs`. The GPU splat (`FluorescenceSimplePlan` groups,
  `GpuSimulator::SetKernels`: up to 4 kernels, the kernel index in `GpuSplatEmitter::plane >> 16`) keeps the default
  two-label scene on the GPU.
- Viewer / block: a label group per target (None, Attachment select + Advanced overrides), a Nuclear pores group, the
  combined auto light; a structure's data layers image it alone. Block: three labels, sites `[x, y, z, structure]`,
  `npcDensity` 0 by default (webSMLM's field unchanged), `abiVersion` 13. The pores' ring layer in `web/scene/core.js`
  and per-structure dye colours are left for a visualisation branch.
- MM: `CellField` rows `NuclearPores_*` (the target rows, `_Mode` Basic per target), `NuclearPoreDensityPerUm2`
  (Advanced) and the geometry (Expert), `<Target>_Binder` (Advanced) + overrides (Expert); `Fluorophores.Mode` removed;
  `Lasers.Preset` `Auto` (spec/MM_DEVICES.md 4). `SampleSettings::SameLabels` compares bit for bit (NaN linkage slots).
- Checks: `label_regression.mjs`, `world_checks.npcs`, golden `npcs` cases, `label_parity`
  (three structures), `scope_parity` two-target cases, `engine_check` (pores, linkage, two-colour movie), the block
  check's pores window, `test_insiliscope.py` (defaults, couplings, GPU = CPU with two labels), `adapter_pixel_hash`
  (TOTAL before pores = the old reference with pores None and MT linkage Legacy; configs `pores`, `pores-dstorm`).

## 22. Excitation geometry: epi, HILO, TIRF (2026-10-13)

Iteration mode (JS first, `PORT_PENDING.md`, commits 02c7378, ff43bbf), then the port on the same branch
`claude/illum-geometry`. The model and its reasons: spec/ALGORITHM.md "Excitation geometry". Core untouched (no ABI
change, golden unchanged).

- `engine/lightfield/Excitation.{h,cpp}` = `excitation.js` (`ExcitationSpec` -> `Excitation`: `F`, `Regime`, `Lateral`, `Depth`,
  `DepthMean`, `At`, `Column` (HILO: 256 midpoints over the crossed heights), `DepthNm`, `Uniform`; `DoseNodes` and
  `HatWeight` went with the stepped history, section 23). The render engine uses `std::exp` (not bit-exact with V8; the parity tolerances below absorb it).
- Options: `illum-profile` (Flat / Gaussian / FlatTop, default Gaussian since 2026-10-20, FlatTop before), `illum-fwhm` (100 % of the FOV's longer side, the width when square),
  `illum-bfp` (default 0; the light preset's `bfpPosition` and the specimen's `illumination.bfpPosition` replace it
  when the preset applies: DNA-PAINT 0.95, nanorulers 1.03), `chamber-height-um` 5 -> 100. `illum-geometry` is
  accepted and ignored (old specs; the viewer's select gave way to the BFP slider). Not kinetic keys. `ScopeBfpPosition`, `ScopeExcitationSpec`.
- `DyeLibrary`: `StatePhysics::lineShares`, `LabelPhysics::ImagerPerPxPerUmPerSec` and `ActivationScale` (PALM's
  spont / lin / quad parts); `LightPresetData` / `SpecimenData` `bfpPosition` (generated, NaN = none).
- `FluorescenceMovie`: `BlinkEvent::excite` (x photons in `CollectFrameEmitters`, so the CPU splat, the GPU emitters and
  the binned blinks get it), the local kinetics (at first dSTORM raw-time queries, PALM activation scale, the windows, and the
  populations' mean field per dose node; since 2026-10-16 every dye's clock on the movie's own clock map, section 23),
  the background
  map (background x lateral at z = 0 + the imagers' collected columns: `Excitation::ImagerMap`, JS `imagerMap`, the
  defocused imager light convolved with the footprint per height, Fresnel-weighted; spec/ALGORITHM.md; made on a
  0.25 um focus grid and blended, `kBackgroundFocusStepUm` = JS `BG_FOCUS_STEP_UM`), `info` gains
  ` illum=<regime>:bfp=:F=:depth_nm=`.
  `PlaneConvolution::SetPlaneFactor` (`PlaneLightFactor::At(k, z0, z1, x, y)`, per occupied cell; the WGSL/D3D11 job
  values are formed on the CPU, so no shader change).
- Checks: ctest `excitation` (`cli/excitation_check.cpp`: the physics vs quadrature and axelrod1981, dose nodes, the
  uniform-F movies per mode = 100 % identical ADU, clipped = no light, nanorulers TIRF vs epi background; 3 s);
  `scope_parity` 9 Excitation cases (C++ = JS: SR 100 %, mean-field >= 99.9 %; now sharded over 4 processes, 3.5 min);
  `drift` and `cli_probes`' history check pin `illum-profile=Flat` (sample-anchored factor; a uniform host clock).
- Adapter (2026-10-13): `Lasers.IlluminationProfile` / `IlluminationFwhmPct` are engine options now (the adapter's own
  2D field, `BuildShapingFields`' `illum`, is gone; `RenderExtras::illumField` stays for `sr_render_check`),
  `Lasers.BfpPosition` (Basic, 0-1.2) replaced `IlluminationGeometry`, read-only `IlluminationRegime` /
  `IlluminationDepthNm` (Advanced), `CellField.IndexMedium` moved to `SampleHolder.MediumIndex` (engine `bf-n-medium`,
  the critical angle for every specimen), `ApplyLightPreset` sets `illum-bfp`. The engine's background map reaches the
  GPU (`FluorescenceSimplePlan::backgroundMap`). Config groups `Illumination` (Epi 0, HILO 0.95, TIRF 1.03, read from
  the light presets and specimens) and `BfpPosition` (`tools/gen_mm_configs.py`).
- *History (2026-10-13/14; replaced on 2026-10-16 by the exact light history, section 23: the levels, bands, regions,
  dark rule, `doseEvents`, `GridCellKeys`, `SetWeightGroups` and the excess are gone; the live drift anchor below stays).*
  The history under a shaped beam (`IlluminationHistory.*`): the clock of a tile is its *dose*, kept in 12 world-z
  bands (inner edges 0.1, 0.2, 0.4, 0.7, 1, 1.5, 2, 3, 4, 5, 6.5 um); a band's weight (`HistoryLightField`,
  Excitation.h) = F x the depth mean over it in 1/16 steps x the footprint's level (HILO: at the band's midpoint): 1 at
  half its peak or more, 1/4 down to 1/8, else 0 (`HistoryLevel`; spec/ALGORITHM.md says why). A clock-0 place the
  history light does not reach (or outside `DyeClock::Extent`) is dark (`GridCellKeys`' dark key, `RegionDark`); the
  mean-field switch takes the area-mean survival of the lit regions x `nZLit`; regions with < `kWindowAliveMin`
  expected windowed dyes are not queried, the others' windows are cached (`MovieCache::Windows`,
  `SampleSource::ContinuousRows` / `MapRow`). `HistoryLight` / `HistoryLightFor` (memoised per
  tile), `ClockSnapshot::Advance(..., light)` (so render-ahead stays on), a snapshot whose bands are equal is one band
  (epi: the old arithmetic). The light is read on the history's grids (`HistoryAxisUm`: the axis on the tile grid,
  `HistoryFocusUm`: the focus on 0.25 um) by the host and `doseEvents` alike, and is uniform when every mounted label is
  DNA-PAINT (`ScopeExcitation(..., &lightKinetics)`); a chunk lit only alike in height keeps one band. Live under
  drift: the drift's z on a 10 nm grid and `FluorescenceMovie::AnchorMeanField` (scenes kept at an anchor within
  `kMeanFieldAnchorUm`, images phase-ramp shifted; off in the cli and the viewer, no JS twin needed). `ClockRegion` has a z range (narrowing the core's z cull), `DyeClock::KeyAtZ` /
  `BandEdges` / `TileUm`; a key filling less than half its bounding box is bisected (was: 2 um blocks). Under a host
  clock and a shaped beam the movie reads dSTORM / PALM events at the history's dose (`doseEvents`: a region queried
  over kMax x the span, times / a_h at the dye's tile and band; photons x the smooth factor). The weighted mean field
  is banded (`PlaneConvolution::SetWeightBands`) and its bleach basis grouped per clock key (`SetWeightGroups`, so a lit
  disc and unlit corners stay fast frames; the basis check indexes each cell's channel). The cells' keys come from the
  tiles' (`GridCellKeys`: per (band, tile) in first-seen order, each cell its tile's) and are reused from the scene slot
  while the grid and the tiles' keys are the last movie's (a live frame: the clocks advance, the partition stays;
  `fl.mean-field-keys-reused`), shared with the scene by pointer (`SetWeightGroups(shared_ptr)`: an unchanged pointer
  keeps the basis without comparing 4M keys).
  A rate-history population (WideField bleaching, pre states, initial ON) groups by the history's light now instead
  (2026-10-14: per key, the rim level of a few overlapping poses made 32 groups, past the basis's 8, and a Chebyshev
  basis rebuilt per frame, 0.5 s each; the stage test's live check 83 -> 17 s), and since the exact dose (2026-10-14,
  spec/ALGORITHM.md) by its exact light: `GridTiles` gives per (band, tile) the key, the excess
  (`DyeClock::ExcessAtZ` / `HasExcess`; `IlluminationHistory` keeps `ex` next to `t`, `HistoryLight` fills the light
  and the exact light, `HistoryLightField::Fill(..., exact)` / `BandExact`) and the exact light now (cached per grid
  and history light, `Impl::histKey`); the weights are per tile (`PlaneConvolution::SetWeightMap`, a channel built
  under it is `mapped`), wb0 = val[key] x S^(e/t) (S the key's survival at clock t, kept as its log next to `val`;
  exp(-lambda e) at t = 0), the basis by rate (`SetWeightRates`; Chebyshev terms
  `ChebTermsFor(lambda x kBasisSpanSec x the largest rate)`; a mapped basis without rates takes its cells' dose), a
  new pose's first basis single (`SetBleachWeights(wb, true)`, `wf.basis-single`), later frames of a movie per tile
  (`RateWeightedFrame`, `fl.mean-field-rate-frame`; not under drift). Its dark rule reads the exact light. A clock
  without tiles (the cli's `--history-before`) keeps the per-cell keys. The blink branch keeps the keys (its weights
  follow the blink kinetics, not one exponential) and the levels.
- Live speed (bench_live Basic 256 px, 4 s per case, 10 ms exposure; main in brackets): dSTORM 72 (61), DNA-PAINT
  72 (100), WideField 82 (100), PALM 58 (100), BrightField 100 (100) fps; at 50 ms every channel 20 / 20. The first
  version (1/16 lateral levels) gave 0-8 fps: regions (788 epi, 2586 HILO), the HILO background map per frame (now
  memoised, rows on threads), the basis fallback per frame, 12 x the history's work per tile (chunk lookups per tile
  run, `Snapshot` tile-major).
- Checks: `adapter_pixel_hash` with `--set Lasers.IlluminationProfile=Flat Lasers.BfpPosition=0
  Lasers.ChamberHeightUm=5` = main's hashes except `illum-bg` (the engine's profile now, 9a01e6ab...);
  `test_insiliscope.py` (defaults, regime / depth readouts, preset -> BFP, clipped = no dyes, TIRF imager background
  < 0.1 x epi), `test_history.py` ("TIRF, then epi": the upper dyes stay fresh), `test_mm_configs.py` (the
  Illumination presets read back their regime).
- Live speed under drift (2026-10-14, 10 ms exposure, 6 x 200 frames, fps; `perf_drift.py`): DNA-PAINT main 84-99 still
  and under drift, the branch's HILO 89-99 still (was 50-70) and 79-100 under drift (was 18-21): the history's light on
  its grids, the uniform PAINT history, the anchor. dSTORM under drift: main 2-40 (its mean field warms up), epi ~26,
  HILO ~10-12 (the anchor, then the shared cell keys; the rest is spread over weights, render, dye counts and events,
  and an unlit initial-ON population stays).
- Viewer and docs (2026-10-14): the Illumination group's **BFP position** slider (0-1.2) with the regime readout
  (`scopeExcitation` of the JS reference: regime, TIRF depth and F, HILO angle and thickness, Clipped), the beam profile,
  width and chamber height (Advanced); a preset sets the BFP (the specimen's override first), a specimen switch
  re-applies it. The cli's `--setup-json` gains `excitation` (regime, u, u_max, F, a section x-z and the axis profile
  of the factor at the line; `cli/scope_probes.cpp`), drawn by the physics figures `light-geometry` and
  `light-geometry-images` (docs/physics/dyes-and-light-path.md). Gallery `light-epi`, `light-tirf`, `light-flat`,
  `nr-paint-epi`.

## 23. Exact light history: the clock map (2026-10-15/16)

Branch `claude/exact-dose` (commits 1f52bd8 .. P4). The model and its reasons: spec/ALGORITHM.md "Exact light
history". It replaced the stepped history of sections 16 and 22 (two lateral levels per 0.25 um tile, 12 z bands,
clock regions queried one by one): every dye of every consumer -- the adapter, the cli, the viewer, the JS reference --
reads its kinetics at the dose at its own (x, y, z), one core query per movie.

- **Core ABI 14** (`ISC_ABI_VERSION` 14; insiliscope.h documents the buffer): `isc_world_set_clock_map(w, v, n)`
  (format `ISC_CLOCK_MAP_FORMAT` 2: grids, depth tables, per structure a mode `ISC_CLOCK_GLOBAL` / `DOSE` /
  `ACTIVATION`, epochs of `ISC_KIN` rows, the bound / total / rate fields, tOpen, the PALM steps, and since format 2
  the bleach fields `bleachTotal` / `bleachRate`), `isc_events_in_map`, `isc_continuous_in_map` (stride
  `ISC_MAP_WINDOW_STRIDE` 12: the event row + the dye's clock and rate), `isc_world_prefetch_map`. A field is a sum of
  terms, scale x bilinear grid in sheared coordinates x depth table (`ISC_CLOCK_TERM` 8 doubles). A uniform map
  answers as the ABI 11 queries bit for bit and in order (they remain, built on the same internals: the viewer's
  localization view, the cli probes, `blink_regimes_check`). `engine/photophysics/clockmap.*` (`ClockMap`, `Eval`, `HasBleach`,
  `BleachEnd`, the fingerprints `fpSchedule` / `fpNow`), `world.cpp` `EventsInMap` / `ContinuousInMap` (per block a
  `MapState`: per-dye schedules on their own clocks keyed by `fpSchedule`, the windows' T-ends indexed per `fpNow`
  when a bleach applies, so a query costs the open windows). JS twin `web/prototype/scope/clockmap.js` and `world.js`
  `setClockMap` / `eventsInMap` / `continuousInMap`.
- **Host** `engine/lightfield/LightRecords.{h,cpp}` (JS twin `web/prototype/scope/light_history.js`): `LightState` (`lit`,
  lines at the sample, the excitation, poses; `MakeLightState(spec, lightOn, ...)`, `LightPoseOf`, `MergeLightStates`,
  `MergeLightPoses`), `LightHistory::Advance(dtSec, light)` (records, chapters, sparse grids G / G2 on
  `LightLatticeUm`, a pose kept to `kLightPoseTolUm` 25 nm, the recent records `kLightRecent` 16 apart),
  `BuildMap(cur, light, box, zLo, zHi, err)` -> an immutable `ClockMapView` (its `Encode`d buffer, `serial`, the
  host's own `Clock` / `Rate` / `ClockAt` / `Hazard`), `T`, `Lit`, `DoseAt` (the background fade), `DoseRate`,
  `Reset`, `Bytes` / `Chapters` / `Records`.
- **Engine**: `FluorescenceMovie::Begin(spec, gpu, err, accel, LightHistory*, const LightState*)` builds the map over
  the query + `kMapMarginUm` (`fl.clock-map`) and queries once (`fl.windows-query` for the windows); without a host
  history a shaped beam gets the movie's own two-record map (the past = `start-sec` at the movie's light,
  `GrowFieldStop`), `RenderScopePhotons(..., past)` the cli's `--history-before`. The windows' bleach is the core's
  (format 2). Mean field on the map's entries: `PlaneConvolution::MappedWeight` (log-bilinear per cell),
  `AnchorDecay` / `RenderDecayed` (frames of a rate population from one Chebyshev basis), `UsedWeights` for the blink
  populations. `PrefetchScope(..., history, light)`.
- **Adapter**: `InSiliScopeCamera::lightHistory_`; a frame's light from `MakeLightState` at its pose (the HILO pivot
  at its focus), counted at the producer as before (shutter, power at the sample, taken or `TimeWhileIdle`); a stack
  is one record over its drift path (`MergeLightPoses`); render-ahead's K-frame movie reads one map, its later
  frames on the open record's rate (no per-frame snapshots); the fade per frame `LightHistory::DoseAt`.
- **Viewer live** (P5, with the merge of main): `LiveScope` keeps a `LightHistory` (a frame: `MakeLightState` at the
  drifted pose, `start-sec` = `T()`, `RenderScopePhotons(..., past, carry, progress, history, light)`, then `Advance`
  per frame once `Lit()`; `LiveFrameInfo::litSec` = `DoseAt` at the FOV centre); ctest `live_scope`. A sub-cell drift
  of the FOV changes each cell's excitation factor (read relative to the scene's axis) without changing the factor's
  key: `PlaneConvolution::Finish` marks the plane factor changed when the axis moves (live frames under drift reused a
  bleach basis made under the old placement, up to 2.5 % off; found by `live_scope`'s recording check).
- **Dye counts** (the mean-field switch, `MovieCache::CountSlab`; found by `viewer_scene`'s data z stack, 2026-10-16):
  the sorted column of dye heights (the live z scrub's speed-up) is built only for a rect asked for again at other
  heights, by strips of 4 um keeping only the heights, sorted by buckets on all cores; a first count is the core's
  `Density3d` again. A whole column's sites at once took > 2 GB of the viewer's WASM heap for a 48 um WideField field
  (the worker aborted); now 592 MB (main's memory), the counts and frames unchanged.
- **Removed**: `Simulation/IlluminationHistory.*`, `DyeClock`, `ClockSnapshot`, `ClockRegion`, `HistoryLevel` /
  `HistoryLightField`, `doseEvents`, `localEvents` / `rawQuery` (and the JS twins), `GridCellKeys`,
  `SetWeightGroups`, `SetWeightBands`, `MeanFieldNode`, `Excitation::DoseNodes` / `HatWeight`, the dark rule.
- **Semantics** (spec/ALGORITHM.md): DNA-PAINT binding and PALM's spontaneous activation on the sample's time T (lit
  or not; T follows `TimeWhileIdle`); a dye no light reaches now is frozen (no photons); the frame counts the whole
  beam down to 1e-4 of its peak; PALM activation older than the recent records is merged (totals exact).
- **Checks**: ctest `world_checks.clock_map` (uniform map = ABI 11 bit for bit for every mode, interpolated clocks =
  per-dye ABI 11 queries, the order rule, cache independence, the bleach ends, threads, bad input), `history_check`
  (folds and maps against brute-force sums, signature rules, an averaged stack record = a per-pose fold, speed gates;
  since 2026-10-27 `history_check --bench`, not a test), `label_parity.mjs` clock-map section (C++ = JS, with bleach cases), `scope_parity`,
  `engine_check`, `tools/test_history.py` ("Edge": no step at the beam's half contour, mean field and dye by dye),
  `adapter_pixel_hash` (Flat / BFP 0: unchanged).

## 24. Fiducial beads on any sample (2026-10-22/23)

Iteration mode (JS first, `PORT_PENDING.md`, commits 4a95ac6 data, df05e91 JS), then the port on branch
`claude/fiducials`. The model and its reasons: spec/ALGORITHM.md "Fiducial beads".

- Data: `data/fiducials/{types,paper_spectra,gold_johnson_christy,gold_mie}.json`, tools `tools/fiducial_spectra/`;
  `tools/gen_dye_library.mjs` emits `DYE_DATA.fiducials` (JS) and `kFiducialComponents`, `kFiducialTypes`,
  `kFiducialEquivalentDye`, `kFiducialDefaults`, `kGoldMie` (C++, `catalog/Catalog.h` accessors `FiducialTypeIds`,
  `FiducialTypeAt`, `FiducialComponentAt`, `FiducialDefaults`, `FiducialEquivalentExtCoeff` / `Qy`, `GoldMie`).
- Core (`engine/structure/beads.{h,cpp}` = `fiducials.js` line for line): params `fidDensity` (0; 0-100 /um^2),
  `fidDiameterNm` (200; 10-2000), `fidDiameterCvPct` (12; 0-50), `fidHeight` (0 Coverslip, 1 OnTop (default since
  2026-10-23; golden `f00` sets 0), 2 Layer),
  `fidLayerUm` (10; 0-1000), clamped in `NormalizeFiducialParams`; `PackingFingerprint` skips `fid*`.
  `World::SurfaceHeightAt` (= `world.js surfaceHeightAt`), `World::FiducialsInRect`; beads on both specimens.
  **ABI 15:** `isc_fiducials_in_window(w, x0, y0, x1, y1, out, cap)`, `ISC_FIDUCIAL_STRIDE` 7 (tx, ty, i, x, y, z um, d
  nm; tile x outer, tile y inner, candidate order). `ISC_WORLD_VERSION` unchanged.
- Engine (`engine/photons/BeadEmission.*`, `engine/imaging/BeadKernel.*`, `engine/imaging/BeadMovie.*`): `FiducialPhotophysics`, `BeadRatePerSec`, `GoldScatteringUm2`,
  `BeadKernel` (`BeadKernelFor` memo of 8 (kernel serial, interpolation, pixel) entries; cores per (plane, diameter
  bin)), `RenderFiducials` (Taylor images or per-frame splats; at one focus only: a host's z sequence splats per
  frame); `SampleSource::Fiducials`. `FluorescenceMovie::Begin`: after the groups' kernels, the beads in the query rect
  and z window, each component's beads at their excitation factor (undrifted centre), kernels shared within 10 nm
  (`SetPsfKernelMemoEntries` counts the components' own kernels up front). `Render`: the beads last in each frame's
  continuous pass, so a GPU host's `populationsOnly` image has them too. Timing phases `fl.fiducials-setup`,
  `fl.fiducials`; the description gains `fiducials=<type>:<beads>_beads:<component>:<nm>:<photons/s>...`. Each bead's
  decay starts at `t0Sec` (the movie's start-sec); under a host's light history (MM, `LiveScope`) at its past light,
  `DoseAt / DoseRate` at the bead (2026-10-23; since 2026-10-30 `LightPastAt` from `DosesAt`, the slide's rule, section
  27), + (start-sec - T) for a render-ahead batch. The bead halo
  (2026-10-23, spec/ALGORITHM.md): `BeadHalo` / `BeadHaloFor` (its own memo of 6, `BuildZernikePsfKernelCache` at
  oversampling 1 and `BeadHaloHalfWidthPx`), `BeadKernel::InnerRadius` / `InnerScale`, `BeadHalo::Extent`
  (`kFiducialHaloMinPhotons` 0.1), `PsfRequestsSameKernel`; JS `beadHaloFor`, `beadHaloHalfWidthPx`, `haloExtent`,
  `innerScale`; the per-frame splats in row bands (`SplatFiducials`, C++ only); timing phase `fl.fiducials-halo`.
- Options (`ScopeMovie.cpp` after `origami-heights`, JS the same place): `fid-type` (names; default
  Gold since 2026-10-23, FluoSpheresDarkRed before), `fid-density`, `fid-diameter-nm` (-1 = the type's `refDiameterNm`, resolved in
  `ScopeFiducialParams` before `p.fid*`), `fid-diameter-cv-pct`, `fid-height` (names), `fid-layer-um`,
  `fid-bleach-half-sec` (288; 28800 before 2026-10-23), `fid-bleach-ref-kwcm2` (1), `fid-dyes` (-1), `fid-blocking-od` (8). The fid params
  are world params (a change is a new world; the packed blocks come back from the cache).
- JS: `Math.hypot(x, y)` in the bead plane's fade became `Math.sqrt(x * x + y * y)` (exact for the integer offsets, so
  C++ = JS without fdlibm's hypot in the engine).
- Checks: ctest `fiducials` (`cli/fiducials_check.cpp`: the light, the bead kernel, bleaching movies), `world_checks.fiducials` (determinism under query
  order, Poisson count, Clark-Evans, diameter spread, the three heights on a World's surface, cells unmoved, C ABI; 1.4 s), golden
  4 `fiducials` cases (step surface; `compare.mjs` reads `fid` lines without a leading count), `scope_parity` 5 bead
  movies (TetraSpeck static images, dark red OnTop Gaussian, gold Layer with scatter and drift, a 0.5 s half-time
  from t = 0, nanorulers with orange FluoSpheres): 100 % identical ADU.

## 25. Nuclear lamina, a third cell-field target (2026-10-27)

Branch `lamin_network`, JS and the port together (no `PORT_PENDING.md`). The model: spec/ALGORITHM.md "Nuclear lamina".

- Registry: `data/specimens.json` CellField target `lamin` (row `NuclearLamina`, prefix `lamin`, structure 2; the
  nanorulers' `docking` moved to 3), the new field `defaultDye: "None"` (`gen_dye_library.mjs` -> JS, `TargetData::
  defaultNone`); `typicalLabels.lamin`, `linkagePresets.defaults.lamin` IgG2-PAINT.
- Core: `BuildLaminForCell` (`engine/structure/cell_pores.*`), `LaminDyesInBlock` (`dyes.*`), params `laminDensity` (0) and
  `laminNpcExclNm` (40), skipped by `PackingFingerprint`; the world builds the lamina lazily per cell (after its pores),
  its blocks walked after the pores' (`ForEachDyeBlock` items carry the structure). **ABI 16:** `ISC_STRUCT_LAMIN` 2,
  `ISC_STRUCT_ORIGAMI_SITES` 3, `ISC_STRUCT_COUNT` 4 (kinetics rows 1 + 6 x 4), `isc_cell_lamin` (stride 6: point,
  outward normal; cell-local). `ISC_WORLD_VERSION` unchanged.
- Engine/cli: the registry's `lamin-*` label options (default dye None), `lamin-density` 2000 (passed as the core's
  `laminDensity`; `p.laminNpcExclNm` the exclusion), `kTargetText`.
- Viewer: the Nuclear lamina label group (Dye None), a Nuclear lamina group (density, pore exclusion; Advanced), the
  pack keys skip `lamin`; the View toggle Nuclear lamina (`showLamin`, off; layer `lamin.points`, GL kind 9: the
  points of the detailed cells from `isc_cell_lamin`, fetched only while it is on). Block: four structures,
  `laminDensity` 0 by default, the docking strands' sites `structure` 3, `abiVersion` 16.
- MM: `CellField` rows `NuclearLamina_*` (from the registry; `_Label` default None), `NuclearLaminaDensityPerUm2`
  (Advanced) and `NuclearLaminaPoreExclusionNm` (Expert); the shipped configs leave the lamina unlabelled.
- Checks: `world_checks.lamin`, golden `lamin` cases (`lam` / `lmd`
  lines), `label_parity` (a lamina world, ABI 16); every default output unchanged (cli reference TIFFs incl. the nanorulers, `adapter_pixel_hash`).

## 26. The bead sample, bead clumps, bead size and PSF range (2026-10-30)

C++ only (the JS reference is retired). The model: spec/ALGORITHM.md "Fiducial beads" (Clumps, The bead sample).

- **ABI 17.** `ISC_SPECIMEN_BEADS` 2 (core `SPECIMEN_BEADS`, `SPECIMEN_COUNT` 3): `World::NoCells()` (specimen !=
  CellField) replaces the `origami_` tests on the cell paths (`CellsInRectPtr`, `FindCell`, `BlockCells`,
  `SetPackedBlock`, `SetCacheDir`, `SurfaceHeightAt`); `ForEachDyeBlock` yields nothing in a bead world. Param
  `fidAggregationPct` (0; 0-90), the clumps in `FiducialField::Tile` (`FID_CLUMP_SALT` 'CLUM', `FID_MAX_CLUMP` 64,
  `FID_TRIES` 8), `InRect` pads one tile when on; `isc_fiducials_in_window` unchanged (stride 7, a clump's beads share
  `i`). `ISC_WORLD_VERSION` unchanged (no cell moves). Consumers: the viewer's ABI check and the block read 17.
- Registry: `data/specimens.json` specimen `Beads` (`targets: []`, `fiducials.densityPerUm2` 0.3 and
  `aggregationPct` 40, `lightPreset` `Beads-561`, a new preset of `data/dyes/light_path.json`), `SpecimenData`
  `firstTarget` -1 / `targetCount` 0, `fiducialDensity`, `fiducialAggregationPct`, `lightPreset`. (A first round had
  20 nm bead types and a per-type light preset; replaced the same day by the diameter and the specimen's preset.)
- Engine: options `fid-aggregation-pct` (`ScopeFiducialParams` -> `fidAggregationPct`), `fid-psf-z-range-um` (14,
  part settings; `FiducialPsfRequest`, its window capped at `kFiducialKernelHalfWidthNm` 3000 nm) and `fid-far-defocus`
  (1, part settings: beyond the beads' stack a Gaussian growing with |dz| from the edge plane's spread, faded in over
  `kBeadFarFadeUm` 0.5 um; 0 = not drawn; no bead is culled by depth any more), `fid-clumps-as-one` (1, part settings,
  `kQualityPresets` Exhaustive 0: a clump as one bead of its volume at its centre of mass), `specimen` 2; the bead sample's `fid-density` and `fid-aggregation-pct` when the
  spec has none and its default z (`ScopeDefaultZ`); `AutoLightPreset` with no target takes the specimen's preset.
- MM: `SampleHolder` position `Beads` (no device of its own: the `Fiducials` rows are its settings),
  `MountSpecimen` sets `fid-density` and `fid-aggregation-pct` from the specimen when 0, OnTop -> Coverslip, and
  refreshes `Fiducials.Height`'s choices (no OnTop on the bead sample); `Fiducials.AggregationPct` (Basic),
  `Fiducials.Height` Advanced -> Basic, `Fiducials.PsfZRangeUm` (Advanced), `Fiducials.FarDefocus` (Expert, On/Off), `Renderer.BeadClumpsAsOne` (Expert, On/Off, a `Renderer.Quality` member); a `Fiducials.Type` pick sets `DiameterNm`
  to its product size, which shows the engine's -1 as that size (10-2000); `BuildSampleSettings` sends the origami
  params only for the nanorulers. A row's tier is fixed when the hub starts, so the diameter and layer stay Advanced
  in MM on the bead sample.
- Viewer: the Sample select's third entry; `BEADS()`, `curTarget()` (the default specimen's first target when the
  mounted one has none), `params().specimen` 2, no packing or cells in a bead world (`noCells`), the scene the beads
  only; the specimen switch sets the density, the aggregation, Coverslip for OnTop, the specimen's light preset, the
  Fiducial beads checkbox and opens the group; the OnTop option hidden there (`syncSpecimen`); rows with `basicWhen`
  (the diameter, the layer thickness: `BEADS`) are Basic in that state (`sync`); a type pick sets the diameter;
  `autoLightPreset` takes the specimen's; the Aggregation slider, the PSF z range.
- Checks: `world_checks.fiducials` (the bead sample: no cells or dyes, OnTop at the radius; clumps: the density
  counts beads, singles 1 - p, mean 1 / (1 - p), touching without overlap, Coverslip heights, one query = its pieces;
  Layer clumps in 3D in the gel), golden `f04`-`f06` (new lines; `f00`-`f03` unchanged), `tools/test_specimens.py`
  and `tools/test_fiducials.py` (MM), physics figure `fid-clumps`.

## 27. The fluorescent slide (2026-10-30)

C++ only. The model: spec/ALGORITHM.md "Fluorescent slide".

- **ABI 18.** `ISC_SPECIMEN_SLIDE` 3 (core `SPECIMEN_SLIDE`, `SPECIMEN_COUNT` 4): a world with no cells and no dyes
  (`World::NoCells`), fiducial beads as on any. No params of its own (the layer is the engine's); goldens and
  `ISC_WORLD_VERSION` unchanged. Consumers: the viewer's ABI check and the block read 18.
- Registry: `data/specimens.json` `Slide` (`targets: []`, `lightPreset` `Slide-561`), presets `Slide-405/488/561/640`
  in `data/dyes/light_path.json` (one line at 0.02 kW/cm^2, the WF presets' filters).
- Engine: `engine/photons/SlideEmission.*`, `engine/imaging/SlideImage.*`, `engine/catalog/SlideDyes.*` (`SlideDyeNames` Mix + `DyeIds()`, `SlidePhotophysics`, `SlideLightPresetId`,
  `SlideMovie`, `RenderSlide`); options `slide-thickness-um` 5, `slide-dye` 0 (Mix; names accepted),
  `slide-conc-micromolar` 10, `slide-bleach-half-sec` 900 (part sample); `ScopeSetup::slideComps`;
  `FluorescenceMovie::Begin` builds the slide after the background map (`BlendedBgSlice`, factored out of it, the
  background's arithmetic unchanged; `BgJob::nodesPerScale`, `Excitation::ImagerMap(..., nodesPerScale)` default 3 =
  before), `Render` adds it after the beads (`SimplePlan::populations`: a GPU host gets it in the populations image);
  `AutoLightPreset` with no target: the slide's dye's preset. `LightHistory::DosesAt` (DoseAt split into the light now's chapter
  and the others, DoseRate at many points, one footprint, and the rate at the beam's peak), `LightPastAt` (photophysics/LightPast.h: the
  past as seconds of the light now + excitation; the beads use it too). Timing phases `fl.slide-setup`, `fl.slide`.
- MM: device `FluorescentSlide` (Basic; rows `ThicknessUm`, `Dye`, `ConcentrationMicroMolar`, `BleachHalfTimeSec`,
  all Basic; a `Dye` pick with the slide mounted applies `Lasers.Preset` `Auto`), `SampleHolder` position `Slide`; its
  rows change no world (`BuildSampleSettings` sends only the specimen), so the light history stays.
- Viewer: the Sample select's fourth entry, `SLIDE()` (`BEADS()` is now the bead sample's id, not "no targets"), the
  group `slide` (shown while mounted; opened at the mount), `params().specimen` 3, the scene its layer and the beads
  (layer `slide.layer`, rep `layer`, 2D: a translucent tint from above, a band 0..h in the x-z view, `fitXZ` counts it;
  `#hud` `data-slide`; the mount zooms the camera's field to ~60 % of the view),
  `autoLightPreset` -> `slideLightPreset` (= `SlideLightPresetId`); the mount and a dye pick set the light.
- Checks: ctest `slide` (`cli/slide_check.cpp`, ~1 s: the half-time and photons per pixel against their formulas, the
  Mix's components, the presets; flat epi = the column, linear in h; bleaching frame by frame and at one half-time;
  TIRF's bottom only; the Gaussian beam's and HILO's centre bleaching first; a light history = start-sec),
  `world_checks.fiducials` (a slide world: no cells or dyes, the bead sample's beads), `tools/test_specimens.py`
  (Slide), `tests/web/viewer_nanorulers.mjs` (the slide), physics figure `slide-bleach`.

## 28. Structured illumination: beams in the back focal plane, the frame program (2026-10-30)

C++ only. The model: spec/ALGORITHM.md "Structured illumination".

- **Engine.** `engine/lightfield/SimPattern.*` (pure): `Beam` (the matrix columns, `BeamColumnNames`, `BeamColumn` /
  `SetBeamColumn`), `BeamSet` (`MakeBeams(type, radius u, polarization, centreAmp)`, `ApplyBeamRow`, the program:
  phases, angles, order, angle0, phase0, the phase drift), `ParseBeamMatrix` / `FormatBeamMatrix`, `FrameLight` /
  `FrameLightAt`, `PatternState` / `PatternStateAt` (rotated, phased beams; `PhaseDriftTurns`), `BeamFieldOf` (Fresnel
  / Axelrod fields over t0, the polarization state), `Pattern` / `CompilePattern` (the DC and fringe terms per line,
  `At` over the envelopes, `PeriodsUm`), `OrdersSeparate`. `Excitation`: `ExcitationSpec` gains `beams`, `fObjUm`,
  `lambdaRefNm`, `lineNm`, `seed`, `expSec`, `frame`; a beam set makes one `Component` per beam of the cycle (angle x
  beam: u, cosI, tanS, F, the shear (sx, sy), the envelope's centre (ox, oy) and width, tirf) and a legacy spec the one
  old component with the old arithmetic (`MakeLegacy`); `Patterned`, `Varies`, `SetFrame` (the state and the per-line
  terms), `At` (the frame's pattern x envelopes per line share), `MeanAt` (the components' sum), `PlaneMean` /
  `MeanPlaneMean` (the exact means over a cell and a plane), `ComponentLateral` / `ComponentDepth` /
  `ComponentDepthMean` / `ComponentDecayUm`, `SpotRadiusUm` / `EnvelopeFwhmUm` (the Fourier pair), `Column` /
  `ImagerMap` on the mean. `ScopeMovie`: options `sim-type`, `sim-polarization`, `sim-phases`, `sim-angles`,
  `sim-order`, `sim-angle0-deg`, `sim-phase0` (part settings), `sim-centre-amp`, `sim-phase-drift-turns-per-sqrt-sec`,
  `sim-phase-drift-turns-per-sec`, `sim-anchor` (Focus / Coverslip: where the beams are in phase, `ExcitationSpec::
  anchorFocus`, `CompilePattern` zRefUm; 2026-10-31; `BeamFrameSign`: a beam and its opposite carry the same lab
  field), `tube-length-mm`, `magnification` (instrument), `frame0` (measurement, internal),
  the `beam.<j>.<column>` keys (instrument; `BeamKeyIndex`, `ScopeSpecSet`, `ScopeOptionPart`), the phase matrix's
  `sim-pair-phase.<s>.<k>` keys (settings; 2026-11-23: the opposing pairs' phase differences per state, degrees;
  `PhaseKeyIndex`, `OpposingPairs`, `PairPhaseDeg`, `BeamSet::pairPhaseDeg`, `ParsePhaseMatrix` / `FormatPhaseMatrix`,
  in the excitation key; MM `Lasers.PatternPhaseMatrix` Expert, the viewer's `simPhases`, setup JSON
  `pattern.phase_pairs` / `phase_matrix`), `ScopeBeamSet`,
  `ScopeBeamMeanKey` (the chapter key's part), `ScopeExcitationSpec` resolving them (the strongest line at the sample
  as `lambdaRefNm`); `ScopeSetup::frame0`. `FluorescenceMovie::Impl`: `varies`, `period`, `StateOf(f)`, `ExciteFor`
  (an `Excitation` per state, memoized), `ExciteAtFrame`, `MeanExciteAt`, `PatternStates`, `NodeOf`, `BgMapFor`
  (the imager part + the flat background x the frame's pattern); the frame loop sets each frame's events' `excite`,
  the per-dye windows' per frame (`accFrame` -1, no carry), the beads' `FiducialMovie::frameScale`; one `MeanFieldNode`
  per state (`patternState`, `sceneZ`, `anchor`, `anchored` moved from `Population`), `BuildMeanFieldNode`, the slot
  key (population x `kPatternSlots` 64 + state), `ExcitePlaneFactor::pitchUm` and the `PlaneMean` path; `SimplePlan`
  empty under a varying pattern; `ScopeMovieInfo::patternStates`. `LightHistory`: `Chapter::Comp` / `grids` per
  component, `Record::fps`, `MakeFootprints` (the legacy component's footprint in the old arithmetic, the others
  `ComponentLateral` in sheared coordinates), terms per component in DOSE, ACTIVATION and the bleach fields, `DoseAt`
  / `DoseRate` summed; `MakeLightState`'s `lightKey` + `ScopeBeamMeanKey`. `LiveScope`: `FrameCounter` /
  `SetFrameCounter` (every frame counts; `frame0` per call; `Advance` counts; `Reset` 0), `LiveFrameInfo::frame`,
  `patternAngle`, `patternPhase`, `patternPeriod`. `Fiducials`: `FiducialMovie::frameScale`.
- **cli.** `--sim-beams "<rows>"` (one argument, the matrix), `--sim-phase-matrix "<rows>"` (the phase matrix: a row
  per state, the pairs' differences in degrees), `<out>.pattern.csv`; `--setup-json` and the viewer's
  setup JSON: `excitation.beams[]` and `excitation.pattern` (`ExcitationBeamsJson`), the probes' `pattern_xy`.
- **Checks.** ctest `sim_pattern` (`cli/sim_pattern_check.cpp`, ~8 s: the fringe, the fields, the cycle, the orders,
  the program, the matrix, the drift, the movie's `frame0`, mean field vs per dye, Off bit for bit), `history_check`
  (SIM3D Gaussian, TIRF-SIM2D: the dose = the brute sum of `MeanAt`, components and terms), `live_scope` (a SIM mode
  in the recording and replay tests, the frame counter), the reference TIFFs of the Off path unchanged.
- **Live speed (2026-10-31, bit for bit).** `Impl::exciteKey` holds `frame0` only under a phase drift (otherwise a state's `Excitation` is `ExciteFor(state)`, the same at any first frame), so the live producers' frames reuse the background slices (`BgMapCache`, 264 ms of every DNA-PAINT SIM frame at 128 px), the plane factors, the state scenes and the survey (its key adds `StateOf(0)`: its lit test reads the first frame's state). A state scene used by a movie at another `frame0` forgets its bleach basis (`MeanFieldSlot::frame0`, `PlaneConvolution::ForgetBleachBasis`): the other states lit its dyes in between, so the basis no longer fits and a full one was made every frame (3.6 s); the single basis is what the changing key made before. Measured (viewer module, Node, live): DNA-PAINT SIM2D 128 px 220-290 -> ~30 ms (Off ~27), 256 px ~320 -> ~105 ms (Off ~90); dSTORM SIM2D 128 px 114-190 -> ~110 ms (Off ~14), 256 px ~400 -> 260-420 ms (Off ~45: its mean field's one image per frame from streamed spectra). Checks: live frames of DNA-PAINT, dSTORM (with a phase drift), PALM, the slide and the beads under SIM2D/3D = the previous module's bit for bit.
- **Continuous dyes of the blink modes at the cycle mean (2026-10-31, the user's choice).** Option
  `sim-frame-pattern-continuous` (default 0; `Renderer.PatternOnContinuousDyes`, Expert; `QualityPreset::framePattern`:
  Exhaustive 1): 0 = `Population::meanLight` for `ISC_STATE_INITIAL_ON` / `ISC_STATE_PRE` under a varying pattern --
  `BuildMeanField` one node (state -1, slot 0, `ExcitePlaneFactor::cycleMean`, spectra not streamed, the bleach basis
  kept across frames), windows' `excite` = `MeanExciteAt`, no per-frame re-splat, the running image carried. 1 = the
  previous output bit for bit (module live and movie cases). Measured (viewer module, 128 px, live): dSTORM SIM2D
  ~110 -> 30-70 ms (Off ~14; noisy). Default dSTORM/PALM SIM outputs change; nothing else does (cli refs, module refs).
- **Memory (2026-10-31, bit for bit).** A state's mean-field scene: a CPU scene in GPU mode too (`BuildMeanFieldNode`:
  `sceneGpu = (gpuMode && !patterned) || (accel && !cpuScene)`, deferred only for GPU scenes, `sceneQueue` lists only
  those), its plane spectra streamed into its sums (`PlaneConvolution::SetStreamSpectra`, `ChannelImage` in batches of
  32, phase `wf.plane-spectra-streamed`); the slide's fringes made per batch of frames before it renders, the least
  recently used beyond `kSlideFringeStates` (32) dropped (`SlideMovie::fringeOrder`); after `BuildMeanField` a
  population's slots of states >= the period (Off: >= 1) freed unless the phase drifts. Under it, for every path: the
  PSF stack's splat sums lazy and in one layout (`PsfKernelPlanes::Sums`, `BlockSumsView`, `PrepareSplat`), the
  viewer module's heap up to 4 GB (`cli/module_unsigned_pointers.js`), an aborted movie worker replaced alone. Checks:
  `tests/web/wasm_heap_check.mjs` (~75 s), `viewer_oom.mjs` (~9 s), the reference TIFFs and module cases unchanged.
- **Not in this round:** the MM adapter's rows and counter (M2), the viewer's rows, readout and preview (M3), the
  GPU mean field under a pattern (the CPU scenes serve; a job cannot see per-frame plane factors yet), the exact
  per-frame dose, stroboscopic programs.

## 29. Ground truth: the dyes' sites and dipoles (2026-11-04)

C++ only; docs/ground-truth.md has the files.

- **ABI 19.** `isc_dye_details_in_window(w, rect, zMin, zMax, ids, nIds, out, cap)`, `ISC_DYE_DETAIL_STRIDE` 11: the
  dyes of `isc_sites_in_window` (same order; with `nIds` > 0 only those ids), each with its binding site (world um:
  where the linkage starts -- the microtubule surface at the protofilament's azimuth, the pore's Nup96 site, the lamina
  point; a docking strand is its own site) and its mean emission dipole (`World::DyeOrientationOf` rotated by the
  cell's `packRot`; NaN for Free). `World::DyeSiteOf` repeats `DyesInBlock` / `NpcDyesInBlock` / `LaminDyesInBlock`'s
  site arithmetic per dye (with no linkage the dye equals its site exactly: `world_checks.lamin`). Goldens and
  `ISC_WORLD_VERSION` unchanged. The viewer's ABI check reads 19.
- Engine: `engine/outputs/GroundTruth.*`, a thread-local sink (`GroundTruthScope`) that `FluorescenceMovie::Begin` /
  `Render` fill when one is in scope (frames bit for bit the same): the frames, the drawn blinks and beads with their
  photons on the camera and the PSF-weighted light under them, the continuous dyes with their photons over the movie;
  at a movie's end one details query over the new rows' dyes (`fl.ground-truth-details`). cli `--gt-out`, `--gt-min`.
  2026-11-04: one `localizations.csv`, rows with at least `minCorePhotons` (300) expected photons in the 500 nm square
  centred on the blink (`kCoreBoxNm`; the kernel plane's oversampled cells times their overlap with the box and the
  camera, `PlaneBoxPart`; a Gaussian PSF by erf; a bead from its sphere-averaged core plane or the point plane, its far
  Gaussian blended as in `SplatFiducial`), the same at any pixel size; it replaced two tables at 5 and 300 photons on
  the camera, which kept far-defocused blinks with almost nothing in their centre.
- Speed (2026-11-04), every file byte for byte (cli scenarios hashed before and after; ctest checks against the old
  code): `World::DyeDetailsInWindow` looks a run of dyes' cell, rotation and assets up once and shares a microtubule
  dye's frames / arc / segment / theta between site and dipole (`DyeSiteIn`, `DyeOrientationIn`; `world_checks.lamin`:
  = `DyeSiteOf` / `DyeOrientationOf` per dye, bit for bit), the id filter an open-addressing table; `EndMovie` keeps a
  re-seen dye's site and asks the core once per chunk. Per frame: footprints over the halo cut's spans only (later:
  the offset from the frame before its blinks, no blink drawn twice; a blink's core first, none short of it measured), bead footprints on threads. Files:
  numbers by `std::to_chars` (`engine/base/CsvNumber.cpp`; ctest `csv_numbers`, also in WASM), rows formatted on all
  cores, a stack's planes on all cores (`vox::Stack::PlaneInto`), `vox::Deflate` with 8-byte run scans, codes reversed
  once per block and zero-word Adler-32 (ground_truth_check: = `cli/deflate_reference.inc`, the old one). Measured
  (128 px, 12 threads): WideField MT + pores 20 f details 2.8 -> 0.8 s, dyes.csv 2.8 -> 0.2 s, stacks 1.4 -> 0.2 s;
  binned blinks 100 f ground truth 5.3 -> 0.6 s; beads with drift 3.8 -> 2.0 s. `web/voxelize.html` deflates its .tif's planes with the same
  `vox::Deflate` (`vox_plane_deflated`; was the browser's CompressionStream: the same pixels, other bytes, a few %
  larger, ~15x slower) and reads the CSV as bytes (the same table bit for bit): 120 MB dyes.csv, 10 nm 2 channels,
  10.6 -> 1.1 s.

## 30. Live stage moves (2026-11-13)

A 1 um stage move in the viewer's live WideField (WASM, 128 px, the default view) cost 110-450 ms against ~4 ms for a
still frame, and 3-7 s by the nucleus edge, where the pores fall under the per-dye limit while the microtubules stay
mean-field; DNA-PAINT moves 60-150 ms. Every frame stays the same, bit for bit:

- **ABI 20.** `isc_continuous_in_map_masked(w, rect, zMin, zMax, tMin, structMask, out, cap)`: the rows of
  `isc_continuous_in_map` of the structures in the mask, in the same order, the other structures' dye blocks skipped
  whole. `FluorescenceMovie::Begin` asks for the structures whose populations need windows (the ground truth's dye list:
  all). By the nucleus edge every live frame had fetched the microtubules' 2.1 M windows and used none (native
  0.6-2.8 s, the viewer 1-3 s a frame there; now ~10 ms). `Density3dInWindow` skips blocks outside its mask too.
  Goldens and `ISC_WORLD_VERSION` unchanged; the viewer's ABI check reads 20; the webSMLM block's `abiVersion` 20.
- **Dye counts of a moved box** (`MovieCache::CountRect`): from a kept count of the same rect size and mask, moved by
  less than half the rect in x and y and its z bounds by less than half the z range (or the same infinite ones), that
  count less the strips and slabs left plus those entered (the core's filter is half-open, so the same number); else
  the core over the box. A live move counted its whole rect again (40-300 ms in the viewer); the viewer's first focus
  step built a column of every dye's height (`SlabColumn`, ~0.8 s for 5 M dyes: WideField's first focus step 1251 ->
  83 ms, later steps ~70 -> ~57 ms). The column is still made where no kept count is near (a jump in focus).
- **The viewer's height columns of a moved rect** (`MovieCache::MovedColumn`, WASM; the survey's quantiles under a map
  that changes with height, HILO): from a kept column of the same size within half the rect, its sorted heights less
  the strips left plus the strips entered (merges: the same multiset). The SIM imaging mode's stage move (128 px, 50 nm,
  threaded module): the survey ~220 -> ~50 ms, a move ~400-450 -> ~160-230 ms. Left there: `MapEntriesFor` (each move
  or focus step builds a new light map, so every tile x height band's clock pair, ~160 k, again: 80-250 ms with
  threads, growing with the focus height under HILO), and a pore population that falls to per dye under a pattern
  (every frame re-splats every dye: ~1.1 s a frame by the nucleus edge).
- **A record's HILO pivot on the dye planes' grid** (`LightPoseOf`, 2026-11-13; every host: viewer, cli, MM): rounded to
  the nearest multiple of `wf-plane-nm` unless already on it (bit for bit there: the default z 0.5 um and 0.1 um steps
  unchanged), so foci within half a plane share a record. Each focus had made a record, and under SIM each record is 6
  terms of every later clock map, every tile x band of `MapEntriesFor`. A 0.02 um-per-frame focus scrub, viewer module
  one thread: SIM2D 1437 -> 800 ms a frame (the last ten 2155 -> 1223), HILO WideField 195 -> 146 ms (max 685 -> 198);
  frames up to 2.8e-3 (SIM) / 1.3e-4 (WideField) of the signal rms off where foci merge. On-grid 0.1 um steps still make
  a record each (SIM focus steps ~200-400 ms threaded; bounded at kLightRecent records). Tried first: keeping each
  place's dose sum across maps -- every grid of a new map differs (72 of 72 terms), nothing to reuse.
- **A DOSE map folds the closed records** (`LightHistory::Build`'s `foldedGrid`, `kLightFoldDose`, 2026-11-13): per
  chapter and component one grid, the merged G plus each lit closed record's footprint x mag x dt node by node, one
  term; the open record stays the rate. The doses are the separate terms' sum up to rounding order (ctest
  `history_check`: every dose and the core's per-dye reads within the old tolerances; its term counts now one per
  component). SIM focus steps of 0.1 um (on the plane grid), viewer module: the frames bit for bit the same as before
  (46 of 46), single thread 1.0 -> 3.7 s growing per step before, ~1.0 s flat after; threaded 200-400 -> 108-165 ms.
- **A plain live WideField scene's next bleach basis made ahead** (2026-11-13; `PlaneConvolution::SetSuccessorOnly`, set
  for a live frame (`MovieCache::live`) without a pattern, one frame, no drift, not `fresh-basis`, and not under the
  adapter's async basis (`SetLiveAsyncBasis`: MM keeps its thread)): RenderFrameProgressive draws as RenderFrame does
  (a basis that no longer holds -- a new pose, new weights -- a new one at once), and past `kPrebuildAt` of a Chebyshev
  basis' span it makes the successor `kPendingPlanesPerFrame` (8) planes a frame (`ChannelImageStep` /
  `ChannelImageFinish`: ChannelImage in parts, the same bits; `FillStepSpectra`: the planes' spectra into the scene's
  cache first, so the adopted basis keeps them, as one made at once does), adopted where the old one ends. The frames
  are today's bit for bit up to the first adoption, then within the basis' tolerance (128 px WideField, 400 frames:
  7e-5 of the signal rms, at most 4 ADU). Native one thread: the frame where a basis ended 170 ms -> at most 36 ms,
  steps of 5-8 ms over ~20 frames, the same total work. Not under a SIM pattern's windowed states (their frames are
  few: they keep an image per frame).
- **WideField kernel spectra kept across a rect move** (`PlaneConvolution::Finish`): they depend on the FFT shape, R, the
  levels and the PSF's version only; they were made again at every move (55-140 ms in the viewer).
- `SetScopeShortcuts(false)` (with `SetPlaneKernelsPerRect(true)`) takes the old path: whole-rect counts, kernels
  per rect, every structure's windows. ctest `live_scope` renders a moving WideField FOV (mean-field microtubules,
  per-dye pores) both ways: the same frames.
- **The spare time between live frames** (`LiveScope::Prefetch`, the module's `isc_live_prefetch(spec, marginUm,
  budgetMs)`: the adapter's idle-time `PrefetchScope` for a `LiveScope`; changes no frame, ctest `live_scope`; phases
  `prefetch.map`, `prefetch.core`). **The viewer does not call it** (wired in and taken out the same day): under a
  light map the core's prefetch walks every block around the FOV on every call, ~6 ms natively but ~250 ms in the
  single-thread WASM against a ~50 ms budget (it is checked per finished item), so the next frame waited and live fell
  to 3-4 fps. Natively DNA-PAINT moves 35 -> 11 ms with it. A memo of the walked region (as `World::Prefetch` keeps
  without a map) would be the way to bring it back.
- Measured in the viewer's module under Node (`tests/web/live_speed.mjs --xstep 1`): WideField moves 110-250 -> 35-45
  ms, the nucleus-edge move 3-4 s -> ~1 s, the frames after it ~1 s -> 5 ms. Native: `live_bench --xstep 1`.
- Tried and dropped: the live mean-field anchor (`AnchorMeanField`) with a wider reach (no gain; frames 0.3-0.5 % rms
  off), fewer dyes (1e-3 of the labelling: moves ~40 ms but no signal). Left: the next frame's bleach basis (~100 ms in
  the viewer), a new row of dye tiles (~220 ms), the per-dye switch's splat sums (~520 ms once).

## 31. BFP light maps (2026-11-19)

Arbitrary light in the back focal plane (spec/ALGORITHM.md "BFP light maps"; branch `bfp-light-maps`). No core change:
goldens, `ISC_WORLD_VERSION` and the ABI unchanged; default outputs unchanged (`bfp-maps` is read only under `sim-type`
6-8; `adapter_pixel_hash` the same).

- **Text options in the spec:** `ScopeSpec` (ScopeMovie.h) carries a `text` map beside the numbers; `ParseScopeSpec`
  reads `key="..."` (`\"`, `\\`, `\n` escapes); `ScopeSpecText`, `Renderer.WriteScopeSpecTo`, `isc_scope_options`
  (kind `text`) and settings files (`cli/settings_file.*`, `web/live/settings_core.js` `quoteText` / `specPair`) write
  them; a settings part's `files` holds the map images its text names (base64; `filesOf` / `filesIn`). The served cli
  reads tab-separated lines: an equation goes on one line, `;` between statements (`BfpOneLine`).
- **Engine:** `BfpExpr.*` (the equations), `BfpMaps.*` (map rasters, the image store `BfpRegisterImage` /
  `BfpFindImage`, a TIFF reader), `BfpField.*` (`BfpLight::Make`: the analysis, the pupil grid, the fields by chirp-Z,
  the slots' rotation and shift shortcuts, the volumes, the memo), `Excitation` maps mode (`Mapped()`, `MapAt`, the
  depth tents per plane as components, `Slimmed()`), `LightHistory` (`depthFor` for any component with a depth table;
  `kLightMapNodes`; closed chapters slimmed). Options `bfp-maps`, `bfp-slots`, `bfp-cycle-frames`, `bfp-z-sample-um`,
  `bfp-samples-per-period` (2026-11-20: N, the one accuracy; Quality 6 / 12 / 24; the tile over the field of view
  `BfpVolume::t`, the pupil's edge rule, `SamplingNote`), `bfp-map-px`, `sheet-thickness-um`, `sheet-width-um`; timing
  phase `fl.bfp-maps` (pupil (", edges"), window, planes, fields, tile, slots, states, time, MB); the memory estimate
  adds the volumes.
- **MM:** `Lasers.Pattern` LightSheet / RingTIRF / Maps (a pick sets `BfpPosition` 0.9 / 1.03 and clears the typed
  maps), `Lasers.BfpMaps` (Expert, one line; refused when it does not compile or names an image not in the store),
  `BfpSlots`, `BfpCycleFrames` (Expert), `SheetThicknessUm`, `SheetWidthUm` (Advanced), `Renderer.BfpZSampleUm`,
  `Renderer.BfpSamplesPerPeriod` (Expert; set by `Renderer.Quality`). MM reads images by path (`img("C:/maps/ring.tif")`).
- **Viewer:** the Pattern's three types; `mv_bfp-maps` (Expert textarea, applied on leaving it or Ctrl+Enter; shows the
  type's equations from the setup job), an Examples list (`web/live/bfp_examples.js`: 9 equation and 6 image examples,
  the PNGs in `web/bfp_maps/` made by `tools/gen_bfp_map_images.py`), Map images… (PNG decoded to an 8-bit TIFF,
  `bfpFileBytes`; sent to every engine worker, `isc_bfp_map_file`), the BFP readout's map wording; the Microscope
  view's BFP panel shows the maps' intensity, the Illumination panel follows the focus (its height moves with Z; the
  focus dashed in the x-z, a fixed mark on the z slider, `Control::mark`).
- **Setup JSON / probes:** `excitation.maps` (equations, error, slots, period, evanescent share, compute time, bytes);
  probes `bfp_map`, `bfp_map_n`, `bfp_map_span`, `bfp_map_u_max`. Figures `bfp-maps`, `bfp-map-images`.
- **Checks:** ctest `bfp_maps` (parser and errors, TIFF = equation, the field vs the analytic beams within 1 % rms,
  unpolarized, tilt shift, focus waist, power, the shortcuts vs the direct sums, the tents, a slim copy; ~2 s),
  `cli_settings` (a part's files), `tools/test_sim.py` (Maps), `tests/web/viewer_sim.mjs` (the maps section),
  `settings_unit.mjs` (text options, files).
- **Speed** (128 px, the first frame with the light made; later frames 0.01-0.3 s): natively LightSheet 0.02 s,
  RingTIRF 0.07 s, a focused radial ring 12 s, the image line focus 6 s. The viewer's single-thread module under Node
  (every example in turn on one live sample): epi 9.9 s (with the world), HILO 0.7, sheet 1.5, ring 1.8, the hexagonal
  lattice image 40, SIM2D 17, the Bessel beam 22-32, the radial / azimuthal rings 72 / 56 (163 / 148 before the reach
  of 99.9 % of the power), the line focus image 59 (95), the underfilled scan 27; the heap up to 2.3 GB (it never
  shrinks). A full-pupil coherent spot: ~2 min natively.


## 32. Large records: frames on disk, movies in strips, a larger field (2026-11-20)

docs/dev/LARGE_RECORDS.md (the plan and the user's decisions). No core change: goldens, `ISC_WORLD_VERSION` and the ABI
unchanged; every movie that is not rendered in strips is unchanged (ctest, `adapter_pixel_hash` the same as before the
branch).

- **A. The viewer's Record on disk:** "write frames to disk" (on by default) writes the frames into the browser's disk
  storage (OPFS, `navigator.storage`; a sync access handle in the worker) as they are made, and the ground truth's
  files beside them; Save downloads disk-backed Blobs (web/live/live.js `DISK`, `diskStore`; web/index.html
  `diskOpen` / `diskWrite`); without the storage the frames stay in memory as before. "save to a file as recorded"
  (where `showSaveFilePicker` exists: Chrome, Edge): the worker posts the frames ('movie-part', or a strip's rows
  'movie-rows' with the job's `rowsOut`), the page writes each at its place in the chosen file (`FILE`, `fileOut`:
  `createWritable`, positional writes), room kept in front for the tags (`tiffHeadBytes` for the frames asked, a
  BigTIFF's, the description + 64 KB), written last by `tiffHead(..., dataAt)` for the frames it has, the file cut
  after them; checks `tests/web/tiff_unit.mjs` (the layout, tifffile), `viewer_live_record.mjs` (whole frames, strips,
  live chunks: the file's frames = the disk storage's Record's; the picker stood in for by an OPFS file).
- **B. Strips:** spec/ALGORITHM.md "Movies in strips" (2026-11-20 follow-up: the strip height counts the movie's blinks,
  `EstimateScopeMemory(..., movieEvents)`; the dye cache emptied between strips, `SampleSource::TrimDyeCache`; one copy
  of a movie's blinks, the core's `EventRowsOut` and `SampleSource::ReleaseBuffersOver` let large query buffers go;
  every output unchanged). 2026-11-23: **core ABI 21** `isc_world_set_dye_cache_hard(w, maxDyes)` (default 1e15 = none):
  past it a query lets the blocks it has finished with go, down to the usual cap; strips set it (`StripDyeHardCap`,
  20 % of the budget) so a strip's dyes are walked through (a 5000 px Record ran out of the viewer's heap in its first
  strip). Answers unchanged, in order (world_checks `caches`); goldens and `ISC_WORLD_VERSION` unchanged; the viewer's
  ABI check reads 21; the webSMLM block's `abiVersion` 21. Engine `ScopeSensorDims`, `ScopeWindowRows`, `window-y0` /
  `window-rows`, `ScopeStripMarginPx`, `ScopeStripRows`, `ScopeNeedsStrips`, `RenderScopeMovieStrips`;
  `Excitation::ImagerMap(..., rowY0, sensorH)`, `NoiseSetup` / the noise maps' `keepY0` / `keepRows`, `ApplyNoiseChain`'s
  `pixelBase`, `GroundTruth::Window`. cli `--strip-rows n` (0: when needed; -1 never), `--estimate`'s `strip-rows=`
  and `strips=`; `TiffWriter::PageRows` / `Rows`. Module `isc_movie_strips`, `isc_movie_plan`, `Module.onMovieRows`;
  `isc_scope_gt_run` in strips when the movie needs them. Checks: ctest `strips` (~9 s), `tiff_writer` (strips = whole,
  byte for byte), `tests/web/strips_unit.mjs` (the module, 6 s, CI `viewer-js`).
- **C. A Record field of its own:** the Record box's field W x H px (empty = live), centred on the stage, up to 16384 px
  (past 4096 px only with the frames on disk: strips); the beam scales with the field (`illum-fwhm` a share of the
  field, the user's choice), which the box says before Start; the world view outlines the field while the box is open;
  a Record in strips takes the CPU path (`movieInStrips`), `isc_wf_begin` refuses a field past 4096 px; a frame past
  4096^2 px plays as its centre; the settings file keeps the field (`size` / `height`, `recordField`, `liveSize`).
  Checks: `viewer_live_record.mjs`, `viewer_save.mjs`.

## 33. The live events query's walk memo, dye positions at 0.1 nm (2026-11-27)

spec/ALGORITHM.md "The live events query" and "Dye positions at 0.1 nm". No ABI change, goldens and
`ISC_WORLD_VERSION` unchanged (no cell moves; the goldens hold the generators' outputs).

- `World::ForEachDyeBlock`: `WalkMemo` (4 windows: the blocks in walk order; valid for unchanged `evictions_` and
  `labelVersion_`, `!deadline_`, `dyeCount_ <= dyeHardCap_`; cleared by `DropCaches` and a label change), the remembered
  walk one `ParallelFor` over chunks of 64 blocks (`used`, `needs`, `prep`), `fn` and `done` in order, the end-of-walk
  eviction as before. `assetFloor_` = the last walk's cell count, the asset cache's least size. Bit for bit.
- `World::DyeStore` (world.h) replaces the block's `std::vector<PackedDye>`: 16-byte records (int16 offsets in 0.1 nm
  steps from the first dye, id, kn; int32 offsets when a block reaches past +-3.27 um), `push_back` returns the dye at
  its lattice position (the generators take `zLo` / `zHi` from it), `operator[]` and the range-for give `PackedDye` by
  value. Lattice: `Steps(v) = floor(v x 1e4 - kPhase + 0.5)`, `Um(g) = (g + kPhase) / 1e4`, `kPhase` 0.3819660112501051.
  **Not bit for bit with before, on purpose**: every dye up to 0.05 nm per axis from the generator's position.
- Diagnostics outside the ABI (declared by the host as `isc::SetWorldThreads` is): `isc::QueryTimesOut` (the calling
  thread's last block walk: walk, cells, generate, prep, take, rows seconds; blocks, prepped, forks, cells, assets
  made), `isc::WorldMemoryOut(IscWorld*, ...)` (blocks, dyes, bytes of records / scheduled blinks / persistent blinks /
  clock-map state / block overhead).
- Engine: `BgDoneMemo` (the finished background map, 2 kept), `SampleSource::LastQuery()` (core seconds, row seconds,
  calls, events), `ScopeMemoryReport` rows `world.*` and `bg.finished`, `kEstBlinkDyeBytes` 39.
- Checks: ctest (42), `live_bench --hash` before / after over 10 scenes for the memo steps (equal), `--dump` for the
  lattice (the differences above).

## 34. Default field and field of view (2026-11-27)

spec/ALGORITHM.md "Default field". Defaults only: `engine/structure/params.h` (jitter 1, density 0.70, cellDiam 20-30,
cellElongMin 0.8, cellBlob 0.6, cellRough 0.05, cellFractalDim 1.2), `ScopeMovie.cpp` options `occupancy` 0.70,
`cell-diam-min-um` 20, `cell-diam-max-um` 30, `size` 256, `Registry/SceneState.cpp` `cellFieldDefaults`, the viewer's
rows and its Cell shape list (`Round, smooth` blob 0.6 first, `Blobby` = the old default), `tools/make_cellfield_block.mjs`.
`ISC_WORLD_VERSION` "2026-11-27". Goldens: old cases explicit on `FIELD0` (bit for bit), new `defaults` cases. No ABI
change. Generated again: `web/live/mm_config.js`, `docs/micro-manager.md`, the viewer modules, `adapter_pixel_hash_ref.txt`.

## 35. Photon arrivals (2026-11-29)

spec/ALGORITHM.md "Photon arrivals"; docs/ground-truth.md.

- Data: `data/dyes/library.json` `lifetime.defaultNs` and per dye `lifetimeNs {main, pre, estimate, notes, refs}`;
  `tools/gen_dye_library.mjs` puts each emitting state's `lifetimeNs` (the dye's, FPbase's, the default) into
  `web/dye_library.js` and as `StateData`'s last member into `DyeLibraryData.inc`. `StatePhysics::lifetimeSec`. Dye
  fields `lifetime-ns`, `pre-lifetime-ns` (`<prefix>-dye.lifetime-ns`, `dye<N>.lifetime-ns`); MM
  `<Target>_DyeLifetimeNs`, `Fluorophores.Dye<N>_LifetimeNs` / `_PreLifetimeNs` (Expert, the dye field rows); the
  viewer's dye field rows. No image changes: goldens, `adapter_pixel_hash` and the cli TIFFs unchanged.
- Engine: `engine/outputs/PhotonArrivals.h/.cpp` (in `ISC_SIM_SRC` and the vcxproj). `GroundTruth::photons`
  (`PhotonSink`; its options `PhotonOptions`, text form `ParsePhotonOptions`). `ScopeMovie.cpp`: `Group::
  excitationPerSec / lifetimeSec / colour`; `Begin`: the continuous dyes (`dyePhotons` in the dye list's loop; the
  windows fetched, and the PSF kernels made, when the photons want the dyes, also in a run that reads no image);
  `Render`: `phPixels` per term, the blinks after the frame's rows. Timing phases `fl.photons-blinks`,
  `fl.photons-pixels`, `gt.photons`.
- A `GroundTruth` is no longer copyable (the sampler's mutex); hosts keep one by pointer.
- Hosts: cli `--gt-photons <1 | options text>` (needs `--gt-out`; parts appended to the file). Module:
  `isc_scope_gt_photons(text)` sets the options of the next `isc_scope_gt_run` (which photons) and
  `isc_scope_gt_files` (format, columns; an error when the kept run holds other photons); the worker's and the
  server's `gt` / `gt-run` / `gt-files` jobs carry `photons` (a text; `files.photons` for the files made as a run
  ends); a file in parts is one entry (the worker's `gtSink`, the server's `SinkFiles`, the packed buffer).
- Time bins (2026-12-04): `bin-ms=<ms>` (`PhotonOptions::binMs`, default 0 = the list; the viewer's box 1 ms) writes
  `photon_bins.tif` = an image stack of the photons per bin and pixel (`PhotonSink::Prepare`, deflated classic TIFF, the
  bin size in the description); a run option (counted in `Take`: no limit on photons, `max` limits cells; `SameRun`
  compares it, `photRunText` has it). The frames' time span comes from `NoteSpan` (ScopeMovie), the pixel size from
  `pixelUm`. Save box `svPhotBin` + `svPhotBinMs` (format and columns off while binning).
- Viewer (`web/live/live.js`): Save box rows `svPhot`, `svPhotFmt`, `svPhotDyes/Beads/Bg/Dark`, `svPhotSub/Src/Wl`
  (Advanced and Expert; `saveOpts().phot`), `photText` / `photRunText`, the run's key `phot`; the multi-D Save has
  Ground truth and the same rows (its settings file's recorded runs through `settings::RenderMovie`).
- Checks: ctest `photon_arrivals` (~1.2 s); `tests/web/gt_unit.mjs` (the module's files with the list = the cli's
  byte for byte, a kept run, parts), `viewer_save.mjs` (the rows, a Save = the cli's), `viewer_mda.mjs` (a plan's
  ground truth and list = the cli's from the zip's settings). Regenerated: `web/dye_library.js`,
  `DyeLibraryData.inc`, the viewer modules, `web/live/mm_config.js`, `docs/micro-manager.md`.

## 36. CSLM excitation (2026-11-27)

spec/ALGORITHM.md "Confocal laser scanning (CSLM) excitation". New `engine/lightfield/ScanSpot.*` (`FocusedSpot`, `ScanProgram`,
`ScanRunsOf`, `ScanPeriodFrames`, `ScanLight`, `MakeScanLight`) and ctest `cslm`. `sim-type` 9 `CSLM` (`SIM_CSLM`,
`SimTypeIsScan`); options `cslm-fov-um`, `cslm-pixel-nm`, `cslm-dwell-us`, `cslm-flyback-us`, `cslm-fill` (part
settings). `BfpLight::Scan`; `Excitation` gets the scan runs, `PerFrameStates`, `PrepareScanPlane` and
`PlaneMeanPrep::scanUses`. Setup JSON gets `excitation.scan`; the panels get CSLM text. MM: `Lasers.Pattern` CSLM,
`Lasers.ScanFieldUm`, `ScanPixelNm`, `ScanDwellUs`, `ScanFlybackUs`, `ScanFill` (Advanced) and read-only `ScanTimeSec`.
Viewer: `mv_cslm-*`, `#patternReadout`, and the Info box's Light. No ABI or golden change; defaults unchanged.
Not yet: the pinhole (confocal detection), the slide's per-frame light, GPU.
2026-11-29: the plane images are shifted lookups into per-plane running sums (`FocusedSpot::GridOf` / `TablesOf`), on a
grid with the lines on its rows, not an FFT per plane and frame. One maker per image (`ScanLight::Made`). Band frames
moved ~3e-4.

## 37. CSLM pinhole (2026-11-29)

spec/ALGORITHM.md "CSLM pinhole: confocal detection on the camera". `FocusedSpot::PinholePassProfile`,
`ScanLight::SweepAt` / `SweepImageOf` (ScanSpot.*); in ScopeMovie.cpp option `cslm-pinhole-au` (default 1 AU, 0 =
none, part instrument with the `cslm-*` rows), `ScopePinholeRadiusUm`, `PinholeKernel`, `PinholePass`, the movie's
`pinhole` / `pinLight` / `PinSweep`. Setup JSON `excitation.pinhole_au`, `labels[].pinhole_um`. MM
`EmissionPath.PinholeAU` (Advanced); a Channel preset `CSLM` (WideField labels, Pattern CSLM, 127.5 ms = one whole scan
of the defaults' raster over 25 um; Advanced and Expert also `ScanFieldUm` 25 and `PinholeAU` 1). Viewer
`mv_cslm-pinhole-au` (Advanced), the pattern readout and the Info box's Light. No ABI or golden change; the default
CSLM frames change (1 AU), `cslm-pinhole-au 0` = the previous frames byte for byte. The re-scan magnification
(2026-11-29): option `cslm-rescan` (default 1, 0.25..5, part instrument), `ScopeRescan`, `PinholeKernel`'s M != 1
quadrature (each plane's sum = the M = 1 one), `FocusedSpot::RadialProfile`; MM `EmissionPath.RescanMagnification`
(Advanced) and `SceneState::RescanMagnification` (the pixel size / M); viewer `mv_cslm-rescan` (Advanced),
`rescanMag()` in mm_config_ui.js; setup JSON `excitation.rescan`.

## 38. Test specimen (2026-11-30)

spec/ALGORITHM.md "Test specimen". Core ABI 22: `ISC_SPECIMEN_TESTTARGET` 4, `ISC_STRUCT_TT_SITES` 4
(`ISC_STRUCT_COUNT` 5, kinetics rows follow), `ISC_DENSITY_TT_CHROME` (bit 30 of `isc_density3d_in_window`'s mask),
`isc_testtarget_coverage` (`ISC_TT_COVER_FLUOR` / `_BF`), `isc_testtarget_place`; params `ttPolarity`,
`ttSiteSpacingNm` (outside the packing fingerprint); `engine/structure/testtarget.*`, `World::ForEachTtBlock` /
`GenerateTtDyes`. Goldens and `ISC_WORLD_VERSION` unchanged (no other specimen moves). Engine: options `tt-polarity`
(Positive / Negative), `tt-site-spacing-nm`, the target's `tt-*` label options; `TestTargetDensities`,
`ScopeTestTargetDensities`, the movie's `TtMovie` (`fl.tt-setup`, `fl.tt`), the photon arrivals' salt 5;
`LabelPhysicsOptions::darkImager`; BrightField `kChromeAmplitude`, `kTtMaxSlices`, `SampleSource::TestTargetCover` /
`TestTargetTopUm`. Data: `data/specimens.json` `TestTarget` (target `chrome`, light preset `Slide-561`),
`library.json` `typicalLabels.chrome`, references `thorlabsR1L1S1P`, `argolight2024`. MM: device `TestTarget`
(`Polarity` Basic, `Chrome_*` label rows, `SiteSpacingNm` Advanced), a `SampleHolder` position. Viewer: group
`testTarget` (`mv_tt-polarity`, `mv_tt-site-spacing-nm` Advanced), the Chrome label group, world-view layer `tt.layer`
(a `testtarget` job on a cell worker: `isc_testtarget_coverage` BF mode over the view; `#hud data-tt`). Checks: ctest
`test_target` (`cli/test_target_check.cpp`), `tools/test_specimens.py` (TestTarget).

## 39. Photons at the sensor, then the detector (2026-12-18)

The engine as libraries, phase 7 (spec/ALGORITHM.md "Photons at the sensor, then the detector"). What a port or a
host must keep in step:

- `imaging::DrawShotNoise(photons, electrons*, W, H, seed, frame, parallel, pixelBase)`: photons -> Poisson counts in
  place on the stream `seed ^ 0x53484F54`; electrons -> the QE map min(1, E / P), 0 where P is 0.
- `ApplyDetectorChain(counts, qeMap*, out, ...)` on the stream `seed`, draws in this order as separate statements:
  Binomial(counts, q) (`CounterBinomial`), Poisson(dark), EMCCD: Poisson(CIC), the register's Gamma; the read
  noise's Gauss. `ApplyNoiseChain` = both with the camera's scalar QE (one expected image).
- `detector::Camera`: `FrameInPlace(photons, electrons*, frame, rowBands, adu)`, `FrameOf`, `Batch` (takes
  `ExpectedBatch::electrons`); `MakeCameraOver` for a host's own maps.
- The GPU twins: `SplatGpu.wgsl` (`noiseAdu(acc, qe, ...)`, `Binomial`, the Dyn head's 40 words, the output buffer's
  second half) and `SplatD3D11`'s HLSL (`KRq`, `BgRq`, `QeMap`, `FrameInfo::extraP`): change one, change all three.
- Each term's quantum efficiency: `StatePhysics::qe`, `EmitterGroup::qe`, `FiducialComponent::qe`,
  `SlideComponent::qe`, the background's `Impl::BackgroundTermQe`; `FluorescenceSimplePlan` carries them to the
  adapter's GPU path.
- Ground truth: `GroundTruth::Label::qe`, `Emitter::qe`; columns `electrons_detected` (localizations, fiducials),
  `electrons_detected_total` (dyes); photon arrivals at the sensor, `sources=dark` gives nothing.
- Re-frozen: `tests/golden_scenes/ref` (every camera frame; the photon images are now photons at the sensor) and
  `tools/adapter_pixel_hash_ref.txt`. Not moved: `spec/golden`, `ISC_WORLD_VERSION`, `ISC_ABI_VERSION`.
