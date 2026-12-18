# Plan: the engine as a set of libraries

Branch `engine-libraries` (from main at 0d3bfca, 2026-12-08). Status, ticked in the commit that finishes each:

- [x] 0 Baseline: speed numbers, every check green, `tools/gen_engine_map.mjs` + first map, the small fixes
- [x] 1 Untangle headers in place (2026-12-08; results below)
- [x] 2 `engine/` created, the clean libraries moved (2026-12-08; results below)
- [x] 3 Core -> structure + photophysics + world_abi (2026-12-09; results below)
- [x] 4 Mixed files split along the component lines (2026-12-10; results below)
- [x] 5 `ScopeMovie` split (2026-12-16; results below)
- [x] 6 GPU as a backend (2026-12-17; results below)
- [x] 7 Output changes (shot noise, dark current, QE) and the re-freeze (2026-12-18; results below)
- [x] 8 C ABI facades and standalone use (2026-12-18; results below)

## Baseline (2026-12-08, main at 0d3bfca, the laptop, 12 threads)

- Native: MSVC build, `ctest -C Release -j 8` 45 / 45 in 58.7 s. WASM: build 178 s, `ctest -j 8` 20 / 20 in 12 s;
  `embed_web_module.mjs --check` up to date (the added export leaves the module's bytes as they were).
- Golden scenes (`python tests/golden_scenes/run.py`, 162 s): 40 pass, **59 fail: every cell-field case**. The
  references were not re-frozen when the footprint starts (PR 57) moved the microtubules: with
  `p.mtFootprintStartPct 0` all 49 cell-field movie cases are bit for bit. Re-frozen the same day (the user's choice): the 59 cell-field
  references rewritten, the other 40 byte for byte as they were; 99 / 99 bit for bit after (138 s).
- Speed (`run.py --bench build/golden_bench_baseline.json`, kept locally; cold s / warm s / warm frame ms):

| Case | Cold | Warm | Frame |
|---|---|---|---|
| paint.128 / .256 | 1.79 / 2.05 | 0.13 / 0.21 | 5.60 / 9.74 |
| wf.128 / .256 / .512 | 1.46 / 2.15 / 7.62 | 0.11 / 0.19 / 0.75 | 0.59 / 2.09 / 9.54 |
| dstorm.128 | 1.42 | 0.31 | 13.99 |
| palm.128 | 1.91 | 0.20 | 5.92 |
| sim.128 / .256 | 5.00 / 6.06 | 1.00 / 1.57 | 42.61 / 71.15 |
| cslm.128 | 2.62 | 0.14 | 1.98 |
| bf.128 | 0.26 | 0.04 | 0.32 |
| sim3d.128 / latticesim3d.128 | 4.67 / 5.31 | 0.42 / 0.97 | 15.50 / 40.88 |
| wf / sim / dstorm / palm / cslm .128.drift | 2.81 / 8.67 / 1.51 / 1.80 / 2.65 | 0.41 / 4.68 / 0.34 / 0.31 / 0.33 | 13.07 / 154.95 / 15.07 / 11.47 / 10.06 |
| live paint / wf / sim / cslm .focus.128 | 1.88 / 1.94 / 4.32 / 3.07 (first frame) | | 10.50 / 34.30 / 111.30 / 52.80 (median) |
| live sim / wf .move.128 | 3.52 / 2.24 (first frame) | | 44.30 / 38.40 (median) |

  These are one run on a laptop: a step is compared by running the bench before and after it in the same sitting
  (`--bench-base`), not against this table alone.
- The map's table carries no line counts (unlike the plan's wording): the map then changes only when a file is added,
  moved or renamed, or its purpose line or a dependency changes.

## Phase 1 results (2026-12-08)

Declarations moved verbatim into headers of their own; definitions stay where they were until the files move.

| New file | Out of | What it ends |
|---|---|---|
| `core/include/insiliscope/diagnostics.h` | hand declarations in `ScopeMovie.cpp`, `cli/scope_wasm.cpp` | hosts declaring core symbols themselves |
| `BlinkEvent.h` | `SMLMSimulation.h` | `SampleSource.h` including the render header |
| `SplatRecords.h` (`GpuSplatEmitter`) | `GpuSimD3D11.h` | the CPU render header and `SplatGpu.h` including the D3D11 header |
| `ImageShift.h` | `Drift.h` | the drift trajectory needing the FFT |
| `KernelBoxPart.h` | `GroundTruth.h` | `Fiducials.cpp` including the ground truth |
| `PsfTypes.h` | `PsfGeneratorBridge.h` | the `ZernikePsf` / `PsfGeneratorBridge` cycle |
| `ScopeSpec.h`, `ScopeLight.h` | `ScopeMovie.h` | `LightHistory.h` including the movie header |
| `Catalog.h` | `DyeLibrary.h` | the `DyeLibrary` / `LightPath` cycle |
| `SimulationParams.h` | `SMLMSimulation.h` | the render header including the noise and drift headers |
| `JvmPsf.cpp`, `JvmPsf.h` | `PsfGeneratorBridge.cpp` | the JNI code inside the kernel memo's file |

- `SimulationParams` = `ImagingParams` (`SMLMSimulation.h`) + `CameraParams` (`SMLMNoise.h`) as bases, plus the drift and
  the frame time; every field keeps its name.
- `Registry/SceneSettings.cpp` flat background without the QE: **no reader**. `PrepareGpu` is the only one and both of
  its callers put the engine plan's background (QE included) in first. Set to 0 with a note; nothing left for phase 7.
- Left for the move (phase 2): `PsfGeneratorBridge.*` into the kernel memo and the splat (both image formation, no
  dependency between libraries involved). Left for phase 5a: the spec readers `LightHistory.cpp` calls are declared in
  `ScopeLight.h` but still defined in `ScopeMovie.cpp`.
- Gate: native ctest 45 / 45 (~90 s), WASM 20 / 20 (10 s), golden scenes 99 / 99 bit for bit (110-150 s), MSBuild,
  the map check. The member order of `SimulationParams` changed, so the viewer module's bytes changed once
  (regenerated; `gt_unit`, `settings_unit`, `strips_unit`, `bf_split_check`: the module's output = the cli's).
- Adapter pixel hash: equal to the reference, but only in some runs: over 14 runs of the three DLLs on an idle machine
  4 passed, 7 differed on `dstorm-ixon` alone, 2 on `mean-field` alone, 1 on `defaults` + `mean-field`. The run-to-run flips are the
  open point CLAUDE.md already names; the gate takes a pass within four runs.
- Speed (`run.py --bench`, sum of 36 walls): baseline 71.9 s, after phase 1 73.9 s and 72.3 s (two runs of one binary:
  the sum moves 2 %, single cases up to 50 %). No change within the noise; the 3 % rule needs a quieter measure than
  one run of this bench (median of three from phase 2 on).

## Phase 2 results (2026-12-08)

`engine/` exists; 10 of its 14 folders hold files (photophysics, world_abi, photons, fieldprop come with phases 3-5).

| Library | Files (new name = old name) |
|---|---|
| base | Parallel.h, Timing.h, MemoryReport.h, CacheDir.h, CsvNumber, Fft2d, FftRadix2.h, ChirpZ.h, CounterRng.h = SMLMCounterRng.h |
| catalog | Spectra |
| motion | Drift |
| lightfield | SimPattern, BfpExpr, BfpField, BfpMaps, Illumination, LegacyField = SMLMBackground |
| structure | BlinkEvent.h |
| imaging | PsfTypes.h, ZernikePsf, ZernikeModes = SMLMZernike, PsfKernelCache + KernelSplat = PsfGeneratorBridge, EmitterSplat = SMLMSimulation, SplatKernel.h/.inl, SplatSse2, SplatAvx2, SplatRecords.h, ImageShift.h + ImageShift.cpp = DriftShift.cpp, KernelBoxPart.h + KernelBoxPart.cpp (cut out of GroundTruth.cpp) |
| imaging/jvm | JvmPsf, PsfResource.h, `psfbridge-java/` |
| detector | Camera = SMLMNoise |
| gpu | SplatD3D11 = GpuSimD3D11 |
| outputs | GroundTruth, PhotonArrivals, Voxelize |
| scope | SimulationParams.h, MemoryBudget, RenderPresets.h |

- **The build.** `engine/CMakeLists.txt` `isc_engine_library(<name> SOURCES ... DEPS ...)`: natively a static library
  `isc_<name>` (an INTERFACE library when it has no source) with `engine/` as its PUBLIC include folder and the
  libraries it uses linked PUBLIC; `isc_base` carries the fp flags (`/fp:precise`, `-ffp-contract=off -fno-fast-math`)
  for all. `insiliscope_sim` is the umbrella: the rest of `Simulation/` plus every engine library. **Under Emscripten
  there is no library per folder** (differs from the plan's "one CMake static library per folder"): the modules are
  built twice, without and with pthreads, so they compile the sources (`ISC_ENGINE_SRC`) themselves, as before.
  `isc_imaging_jvm` (JvmPsf.cpp) is the only target with the JNI include folders. The SplatAvx2.cpp AVX2 flag is set in
  `engine/imaging/CMakeLists.txt`.
- **The split of `PsfGeneratorBridge.*`**, functions unchanged: `PsfKernelCache.*` (the memo, the disk store, the
  compute, half width, sample cap, memory, the Cramer-Rao line) and `KernelSplat.*` (block sums, the type's members, the
  halo cut, the splat). Every former includer takes both headers.
- **Differs from the plan, asked first (the user's choices):** `PsfResource.h` moved with `JvmPsf.cpp` to
  `engine/imaging/jvm/` (the plan kept it in the adapter; `inSiliScope.rc` includes it from there);
  `psfbridge-java/` moved in this phase (build-dll.yml, BUILDING.md, CLAUDE.md, .gitignore follow).
- **Not moved yet**, each blocked by a mixed file that phases 4-5 split: the gpu hosts (`WidefieldGpuHost`, `SplatGpu`,
  `WidefieldGpuD3D11`, the `.wgsl` files, `WidefieldGpuHlsl.inc`: they include `WidefieldRender.h`), `BinnedBlinks`
  (the same), `BlinkExpectation` and `Catalog.h` (`DyeLibrary`), `ScopeSpec.h` / `ScopeLight.h` (their code is in
  `ScopeMovie.cpp`), and the mixed files themselves. The two `.wgsl` files' comments still name `GpuSimD3D11.cpp` /
  `SMLMCounterRng.h` (naga is not installed on this machine, so `gen_wf_gpu.mjs` could not be re-run).
- **The lists.** `cli/CMakeLists.txt` `ISC_SIM_SRC` is down to the 16 files left in `Simulation/`; the vcxproj and its
  filters list every moved file (several were missing from one of them before); `tools/build_adapter_linux.sh` globs
  `engine/*/*.cpp`; `tools/wine_wf_gpu_check.sh` names the new paths (**not run here**);
  `tools/fft_bench`, `pages.yml` (`engine/**`), `build-dll.yml`. The map's list check still reports the files of
  `core/` and `Simulation/` that the vcxproj or its filters lack (enforced once those move).
- Gate, after each of the five batches (commits 9cb420a, e2ecdce, 8a14bc9, 061c3df, 6958548): native ctest 45 / 45
  (78-97 s), golden scenes 99 / 99 bit for bit (115-129 s), the MSBuild DLL, the adapter pixel hash equal to the
  reference (within two runs in every batch), WASM ctest 20 / 20 (10-15 s), the map check, and
  with the module re-embedded `settings_unit`, `gt_unit`, `strips_unit`, `bf_split_check` (the module's output = the
  cli's). The viewer module's bytes change with the order of the sources, so it was regenerated once, at the end.
- Speed (`run.py --bench`, three runs, median per case, sum of 36 walls): 58.9 s against the baseline's 71.9 s and
  phase 1's 72-74 s. **Not a gain to claim**: single cases differ by 20-40 % between sittings on this laptop in both
  directions (wf.512 cold 7.6 / 9.9 / 6.0 s over the three sittings; sim.128 warm 1.0 / 1.2 / 0.7 s). The bench shows
  no slowdown, and cannot check a 3 % rule; that needs both builds run alternately in one sitting.

## Phase 3 results (2026-12-09)

`core/` is gone; `engine/` has 15 units (222 files, 49 dependencies in the map). `ISC_ABI_VERSION` and
`ISC_WORLD_VERSION` unchanged, every output bit for bit.

- **Step A (cbbe929), the move.** `core/src` -> `engine/structure/` with the plan's names (`cell_outline`,
  `cell_packing`, `cell_cytoplasm`, `cell_microtubules`, `cell_pores`, `origami*`, `testtarget`, `beads`,
  `blockstore`, `params`, `world`), `capi.cpp` / `wasm_entry.cpp` / `include/insiliscope/` -> `engine/world_abi/`,
  `rng.h`, `jsmath*`, `parallel` (-> `WorldPool`) -> `engine/base/`. The block store's key takes the world version
  as an argument (`World::SetCacheDir(dir, version)`), so structure does not include the ABI header.
- **Step B (d3c86c2).** The nuclear lamina cut out of `cell_pores.*` into `cell_lamina.*`, functions unchanged.
- **Step C (e9f4571), the split of `World` and `dyes`.** `structure::World` keeps geometry, dye generation, the
  block walk and its caches; a dye block carries a slot for one sidecar (`World::BlockSidecar`, `DyeBlock::side`), so
  the LRU and eviction stay the world's. `photophysics::Kinetics` (over a `World*`) holds the labels' kinetics, the
  kinetics history, the clock map and the event / continuous / prefetch queries; its per-block state is that sidecar
  and it enters the walk through `World::WalkDyeBlocks`' prep / needs callbacks. `dyes.*` became
  `structure/dye_sites.*` (sites, linkage, orientation, `Labelling`) and `photophysics/schedules.*` (the rate row
  `KineticRates`, `KineticsHistory`, `LabelKinetics`, blink schedules, persistent blinks); `clockmap.*` moved to
  photophysics. The ABI's handle is a `World` plus its `Kinetics`; `isc_world_set_label` keeps its vector and feeds
  both, refusing in the old order.
- **Namespaces (e5d0ba5).** `isc::structure`, `isc::photophysics`; base stays `isc`. `isc::QueryTimesOut` (the
  hosts' `diagnostics.h`) is a forwarder in `capi.cpp`.
- **The user's choices (asked first):** the ABI header keeps its include line (`insiliscope/insiliscope.h`); the two
  namespaces; `rng.h` / `jsmath*` keep their names, `parallel` -> `WorldPool`; the world version handed in; the rate
  row renamed `KineticRates` and the new class named `Kinetics`; `Label` = `structure::Labelling` +
  `photophysics::LabelKinetics` (the reserved `motion` and `offTargetCount` in structure's half).
- **The build.** `isc_engine_library(... WORLD_SOURCES ...)` names the world model's sources: under Emscripten they
  are the library `insiliscope_core` / `_mt` (`engine/world_abi/CMakeLists.txt`), natively `insiliscope_core` is an
  INTERFACE target over `isc_world_abi`. The vcxproj and its filters list the new files (filter
  `enginephotophysics`); `tools/wine_wf_gpu_check.sh` globs the new folders (**not run here**).
- **Tests.** The white-box tests use `tests/parity/kinetic_world.h` (`KineticWorld`: a `World` with its
  `Kinetics` behind the old calls, the two stats merged).
- **Diagnostic only:** `World::MemoryOut`'s per-block row counts the smaller block plus the sidecar where a block
  has kinetic state.
- Gate after step C and after the namespaces: native ctest 45 / 45 (91 / 55 s), golden scenes 99 / 99 bit for bit
  (106 / 147 s), the MSBuild DLL and the adapter pixel hash equal to the reference on the first run, WASM ctest
  20 / 20 (9 / 14 s), the map check; with the module re-embedded `settings_unit`, `gt_unit`, `strips_unit`,
  `bf_split_check` (3-16 s each).
- Phase-end checks: `tests/web/viewer_save.mjs` 88.5 s, `viewer_remote.mjs` 23.3 s and
  `tests/remote/server_check.mjs` 8.8 s (the Linux server rebuilt in WSL), `test_insiliscope.py` 232 s,
  `test_cellfield_stage.py` 98 s, `test_history.py` 50 s, `test_sim.py` 28 s: all pass.
- **Speed, measured as an A/B in one sitting** (the commit before the split, d3c86c2, built beside the current one;
  `run.py --bench` three times each, alternately; median per case): cold sum 61.8 -> 58.8 s (-4.8 %), warm sum
  16.9 -> 16.7 s (-1.4 %). Live DNA-PAINT 512 px (`live_bench`, 60 frames, four alternating runs): 96.5 -> 97.9 ms a
  frame, runs of one build 92-101 ms. No slowdown to see; the spread of a sitting is ~5 %, so this cannot show a
  3 % change either way. Against the stored baseline file the same build read warm +36 %: sittings are not
  comparable, later phases use the A/B.

## Phase 4 results (2026-12-10)

The mixed files of `Simulation/` are cut along the component lines, functions unchanged; `engine/` has 18 units
(267 files, 79 dependencies in the map). `ISC_ABI_VERSION` and `ISC_WORLD_VERSION` unchanged, every output bit for
bit. A commit per file:

| Commit | Was | Now |
|---|---|---|
| 12f46ec | `ScanSpot` | `lightfield/ScanSpot.*`; the pinhole members' code `imaging/Pinhole.cpp` |
| 61b7a95 | `Excitation` | `lightfield/Excitation.*`; a layer's collected light `imaging/LayerCollection.cpp` |
| 16e95a9 | `DyeLibrary` (data half) | `catalog/Catalog.*` + `DyeLibraryData.inc`; the camera presets' helpers in detector |
| e75fbf7 | `LightPath` | `lightfield/LightPath.*` (whole: the user's choice) |
| e113eb4 | `DyeLibrary` (physics half) | the new `engine/photons`: `StatePhysics.*`, `LabelPhysics.*` |
| a8ee3e4 | `Slide` | `catalog/SlideDyes.*`, `photons/SlideEmission.*`, `photophysics/LightPast.*`, `imaging/SlideImage.*` |
| f6569a9 | `Fiducials` | `photons/BeadEmission.*`, `imaging/BeadKernel.*`, `imaging/BeadMovie.*` |
| 3520fbe | `SampleSource` | the new `engine/sample`: `Sample.h`, `Sample.cpp`, `SampleKinetics.cpp` |
| b752501 | `LightHistory` | `lightfield/LightRecords.*` (class `LightHistory`: records, chapters, folds), `photons/ClockMapView.*`, `base/SpecValues.h` (`ScopeSpec`, `KineticEnv`); `MakeLightState`, `BuildMap` wait in `Simulation/LightHistoryBuild.cpp` (they read the spec: phase 5) |
| e2a3392 | `BrightfieldRender` | `sample/IndexVolume.*`, `lightfield/Condenser.*`, the new `engine/fieldprop` (`Multislice.*`), `imaging/TransmittedImage.*`; `BrightfieldScene` stays in `Simulation/` as the owner of the three until phase 5 |
| 7928a0b | `WidefieldRender` | `sample/DensityPlanes.*`, `photophysics/WidefieldBleach.*` + `BleachWeightMap.h`, `lightfield/PlaneLightFactor.h`, `base/AsyncTrash.*`, `imaging/PlanePsf.*`, `imaging/PlaneImages.*`, `imaging/PlaneConvolution.h` with `PlaneConvolution.cpp`, `PlaneConvolutionSpectra.cpp`, `PlaneConvolutionFrames.cpp` |
| fd23992 | the scene's bleach basis members | `photophysics/BleachBasis.*`: a class (state + `Build`, `Coefficients`, `AnchorCoefficients`, `ChebTau`, `DecayFrom`, `DecayCoefficients`) that names no imaging type |
| 9a6925f | `WidefieldGpuHost`, `WidefieldGpuD3D11`, `SplatGpu`, the shaders | `gpu/PlaneGpuHost.*`, `gpu/PlaneGpuD3D11.*`, `gpu/SplatGpu.*`, `gpu/*.wgsl`, `gpu/WidefieldGpuHlsl.inc` |
| 1567b3a | `BlinkExpectation`, `BinnedBlinks` | `photophysics/`, `imaging/` (whole) |

- **The user's choices (asked first):** the library `sample`; `LightPath` whole to lightfield; `LightHistory`:
  move what can move; the two scene classes split now, "same members, defined higher" (a class's methods may be
  defined in several libraries' files); one-line helpers copied per file; BrightField: the four parts, the owner
  `BrightfieldScene` waits for the orchestrator; the bleach basis a class with methods, in photophysics, the plane
  light factor in lightfield; the type names changed now, by the table: `WidefieldScene` -> `PlaneConvolution`,
  `WidefieldSceneSpec` -> `PlaneConvolutionSpec`, `WidefieldDyeGrid` / `DyePlanes` / `DyeTiles` / `SparsePlane` ->
  `DensityGrid` / `DensityPlanes` / `DensityTiles` / `DensityPlane`, `WidefieldPsf` -> `PlanePsf`,
  `WidefieldImages` / `DriftFrames` -> `PlaneImages` / `PlaneDriftFrames`, `WidefieldGpuJob` / `Accelerator` ->
  `PlaneGpuJob` / `PlaneAccelerator`, `WidefieldWeightMap` -> `BleachWeightMap`, `WidefieldPlaneFactor` ->
  `PlaneLightFactor`, `BrightfieldDriftFrames` -> `TransmittedDriftFrames`, the GPU hosts -> `PlaneGpuHost` /
  `PlaneGpuD3D11`. Kept: `WidefieldPhotophysics`, `BrightfieldScene` / `Spec` / `Quality`, the option and
  property names (`wf-plane-nm`, `Renderer.WideField*`), the timing phases (`wf.*`), the shader entry names.
- **Forced on the way (not asked):** `photons/ClockMapView.*` is not `ClockMap.*`: the MSBuild project has one flat
  object folder and `photophysics/clockmap.cpp` exists (LNK2019 / LNK2005 until renamed; a stale `.obj` of a removed
  same-named file must be deleted). `ScopeSpec` and `KineticEnv` went to `base/SpecValues.h` so `LightRecords.h`
  does not include the orchestrator. `WidefieldCollectionEfficiency` was a copy of `catalog/Spectra.h`'s
  `CollectionEfficiency` (the same arithmetic): with the agreed name they are one function. `PlaneGpuD3D11.cpp` is a
  source of `isc_gpu` (empty off Windows, as `SplatD3D11.cpp`), so the `wf_gpu_d3d11` check links it instead of
  compiling it and the map's CMake exception for it is gone. `widefield_check`'s own `BleachBasis()` function is
  `BleachBasisCheck()`.
- **Left in `Simulation/` for phase 5:** `ScopeMovie`, `ScopeSpec.h`, `ScopeLight.h`, `ScopeResolved.h`,
  `LiveScope`, `LightHistoryBuild.cpp`, `BrightfieldRender` (the scene owner), `BrightfieldLive`; and the
  adapter's `SharedStageState.h`.
- **Not run here:** `node tools/gen_wf_gpu.mjs --check` (naga is not installed on this machine; the WGSL changed in
  comment lines only, the generated HLSL not at all) and `tools/wine_wf_gpu_check.sh` (Linux, Wine, mingw; its hand
  list of sources, stale since before this phase, is the engine folders' sources now).
- Gate after every step: native ctest 45 / 45 (83-120 s; once 257 s on a loaded machine, 46 s on a quiet rerun),
  golden scenes 99 / 99 bit for bit (107-243 s), the MSBuild DLL and the adapter pixel hash equal to the reference
  (on run 1-4 of 4: `dstorm`, `dstorm-ixon`, `mean-field` differ from run to run on one DLL, as before), WASM ctest
  20 / 20 (10-13 s), the map check; with the module re-embedded `settings_unit`, `gt_unit`, `strips_unit`,
  `bf_split_check` (3-20 s each).
- Phase-end checks: `tests/web/viewer_save.mjs` 40 s, `tests/remote/server_check.mjs` 8 s and `viewer_remote.mjs`
  22 s (the Linux server rebuilt in WSL: GCC compiles the new tree), `test_insiliscope.py` 254 s, `test_cellfield_stage.py` 101 s, `test_history.py` 48 s, `test_sim.py` 21 s: all pass.
- **Speed, an A/B in one sitting** (the phase start 795f605 built beside the current tree; `run.py --bench` three
  times each, alternately; median per case): cold sum 55.00 -> 55.03 s (+0.1 %), warm sum 11.87 -> 11.83 s (-0.3 %);
  the cases that moved most are within their own run-to-run spread (`sim.128.cold` 3.88-4.31 against 4.08-4.32 s).
  Live DNA-PAINT 512 px (`live_bench`, 60 frames, four alternating runs): 57.9 -> 57.3 ms a frame. Live WideField
  256 px (200 frames, eight alternating runs; runs of either build fall at ~14 or ~18 ms): median 18.3 -> 18.2 ms.
  No slowdown to see.

## Phase 5 results (2026-12-16)

`ScopeMovie` is split. `adapter/inSiliScope/Simulation/` holds only the adapter's `SharedStageState.h`; the
orchestrator is `engine/scope`. The map: 17 units, 325 files, 82 dependencies. `ISC_ABI_VERSION` and
`ISC_WORLD_VERSION` unchanged, every output bit for bit. 64 commits, 9166560 .. 5751d86:

| Part | Commits | What |
|---|---|---|
| move | 9166560 | everything left in `Simulation/` whole into `engine/scope` (names kept); `insiliscope_sim` is an umbrella without sources |
| 5a | 60d25e6 .. 4ff9a70 (20) | `ScopeMovie.cpp` 11 093 -> 5 116 lines. Down (code that takes no spec): `detector/NoiseMaps`, `imaging/PinholeKernel`, `SlideImage` (+ the slide's OTF), `UnitSplat`, `BackgroundMap`, `sample/DyeIndex`, `photons/PopulationClock`. In scope, per subject: `Options.cpp`, `SpecCamera`, `SpecLight`, `SpecTestTarget`, `SpecLabels`, `SpecPsf`, `Setup.*`, `Cache.*`, `BrightfieldMovie.*`, `GeometryJson.cpp`, `MemoryEstimate.cpp`, `Prefetch.cpp`, `Strips.cpp`, `ScopeInternal.h` |
| 5b | aa64074 .. 9a2382c (6) | `scope::Context` (`Context.h`, `ContextState.h`): the orchestrator's own state; lightfield's (BFP image store, BFP light and scan-light memos); imaging's (kernel memo, background maps, bead kernels and halos, slide OTF, pinhole kernels, binned-blink spectra); sample's dye index prefetch; `imaging::PlaneBackground` (trash thread, async bases, kernels-per-rect); one `ScopeShutdown()` |
| 5c | 65fa35f .. 1beb2a1 (7) | the stage interfaces, each defined and wired: `detector::Camera` (`CameraStage.*`), `fieldprop::ExitFields`, `lightfield::LightField`, the sample forms (`sample/SampleForms.*`), `photons::States`, `photons::Emission`, `imaging::Imager` |
| 5d | 93b847e .. 6e14958 (7) | `photons::PopulationKinetics`; kernels and scenes into the CPU imager; `photons/WeightEntries.*` (the weight entries' and the survey's computation); image formation in a file of its own; `MakeScopeSetup` a part per component; the memory estimate's bytes per library; the movies and `RenderScopePhotons` share their steps |
| 5e Begin | 7bc8a3f .. 4be54fc (10) | `Begin` = 14 steps (`BeginWorld`, `Groups`, `Light`, `BlinkRegimes`, `KernelsAndEvents`, `Beads`, `BlinkLists`, `Populations`, `Windows`, `GroundTruthDyes`, `Scenes`, `Background`, `Slide`, `TestTarget`), what they hand on in `BeginWork`. Down: `lightfield/LightKey.h`, `imaging::OwnBeadKernels`, bead emitters in photons, `outputs/DyeArrivals.h`, the background job's key and per-pixel map, the slide's node light and past light |
| 5e Render | 18a0629 .. 46bbd83 (8) | `RenderWork`; the batch loop = `BatchLight`, `FrameBlinks`, `FrameContinuous`, `FrameGroundTruth`, `BatchNoise`, `BatchHandOver` (the light terms' summation order unchanged). Down: `outputs::PhotonPixelTerm`, `outputs/BlinkTruth.h` |
| 5e imager | 209d75b, 0dcfdac, 70c2ccf, 1bd0970 | `imaging/ImagerSetup.h` (scope resolves the spec; imaging never sees one), `photons/Populations.h` (`Group`, `Population`), `imaging/SceneStore.h`, `imaging/CpuImager.*` (was `scope/MovieImager.cpp`) |
| 5e names | 5751d86 | `sim::scope::Movie` (`FluorescenceMovie` = its alias for the hosts); `scope/Movie.h`, `Spec.h`, `Light.h`, `Resolved.h`, `Movie.cpp` |

- **The user's choices (asked first).** 5a: code that reads a spec stays in scope as per-subject files, only
  spec-free code moves down; move whole, then cut; the public headers keep their names until 5e. 5b: caches as
  explicit arguments; caches, threads and switches in the context (also the BFP light memo, the scan-light memo, the
  pinhole memos, the binned-blink spectra, the BFP image store with scope wrappers for the hosts); the entry points
  unchanged on a default context; the scenes' background work as a pointer set on each scene; one `ScopeShutdown()`.
  5c: concrete classes and plain structs, abstract only `Imager` and `Camera`; new types in `sim::<library>`, nothing
  existing renamed; each commit defines and wires; States and Emission both in photons with the rate an argument of
  the per-dye functions; ExitFields wired into `BrightfieldScene`; the imager one method per light term, the GPU
  splat path left in `Render`, the host accessors untouched. 5d: `Population` in member structs; kernels and scenes
  into the imager; the weight entries' computation to photons with the memos in the scope cache. 5e: a named step per
  sub-phase with the library's computation moved down in the same commit; the imager into imaging in four commits;
  the rename with an alias; lighter gates per step from 2026-12-16 (cli build, golden scenes, pixel hash), the full
  gate every third step and at the end of a unit.
- **Where it differs from the plan's table.** The clock helpers are in `photons`, not `photophysics` (they use
  `ClockMapView` and `LabelPhysics`), eleven of them inline (as calls live SIM3D was 8 % slower). No `LightRecords`
  type was added: `LightHistory` in lightfield is it. `CameraStage.*`, not `Camera.*` (the noise chain's file).
  `photons` now depends on `sample` (the weight entries are laid out on the density grid). `Group`'s wavelength
  sampler is an array in the movie (its type is in `outputs`). The CPU imager reaches the movie through references
  (`CpuImagerHost`, `SceneView`): `Group` / `Population` hold no imaging objects, and the mean-field callbacks moved
  with it. `kMeanFieldAnchorUm` stays in the public scope header; the imager gets it through its setup.
- **Left for phase 6:** the GPU splat path in `Render` beside the imager; the hosts' `MeanFieldScene()` /
  `SimplePlan()`; `LiveScope`'s own live noise and the adapter's direct noise calls (not through
  `detector::Camera`).
- **Gates.** Full gate (native ctest 45 / 45 in 65-158 s, golden scenes 99 / 99 bit for bit in 110-281 s, the
  MSBuild DLL and the adapter pixel hash equal to the reference, WASM ctest 20 / 20, the map check, the module
  re-embedded with `settings_unit`, `gt_unit`, `strips_unit`, `bf_split_check`) after every step of 5a-5d and of
  `Begin`, then on every third step and each unit's end; the lighter gate between. The pixel hash needed 2-3 runs on
  several gates (`dstorm`, `dstorm-ixon`; four failed runs once, 4 of 6 passes at the commit before against 6 of 8
  with the change: the known flake). The ground truth and photon lists of twelve small movies (WideField, SIM2D with
  drift, dSTORM, PALM, DNA-PAINT, beads, CSLM with a pinhole) byte for byte against the early-5c cli.
- **Not run here:** `node tools/gen_wf_gpu.mjs --check` (naga is not installed; no WGSL changed) and
  `tools/wine_wf_gpu_check.sh` (Linux, Wine, mingw).
- **Phase-end checks:** `tests/web/viewer_save.mjs` 38 s, the Linux server rebuilt in WSL (GCC),
  `tests/remote/server_check.mjs` 12 s and `tests/web/viewer_remote.mjs` 22 s, `test_history.py` 39 s, `test_sim.py`
  14 s, `test_cellfield_stage.py` 77 s, `test_insiliscope.py` 126 s: all pass. **Found by the Linux build:**
  `scope/SpecLabels.cpp` used `std::strlen` without `<cstring>` since its cut in 5a (MSVC and Emscripten take it
  through other headers; GCC does not): fixed in the closing commit. The per-step gate has no GCC build; the CI has.
- **Speed, A/B in one sitting against the phase-4 end** (9f5e44c built beside the tree; `run.py --bench` seven times
  each, alternately; a machine at ~60 % load from other programs): cold, sum of the cases' medians 56.12 -> 55.12 s
  (-1.8 %), of their minima 50.09 -> 48.32 s (-3.5 %); warm 12.13 -> 11.82 s (-2.5 %) and 10.77 -> 10.68 s (-0.9 %).
  Live frames (`live_bench`, 8 alternating runs of 200 frames; median, minimum in ms a frame), all threads:
  WideField 256 px 12.6, 9.6 -> 11.5, 10.5; SIM2D 256 px 31.7, 28.0 -> 32.8, 29.3; DNA-PAINT 512 px 89.2, 86.4 ->
  91.1, 70.7. One thread, the minima over two sittings: WideField 18.4 -> 18.0, SIM2D 66.9 -> 65.8, DNA-PAINT 215.7
  -> 217.3 (single runs of one build spread by 30 % on this laptop; a first sitting's medians read +16 % and +20 %,
  a second sitting across four builds on a quiet machine read level). No slowdown to see; one-thread live frames
  cannot be resolved below ~10 % here.

## Phase 6 results (2026-12-17)

The GPU is a backend behind the stage interfaces. Every CPU output bit for bit; the GPU frames byte for byte with the
frames before the phase on this machine (Intel Iris Xe). `ISC_ABI_VERSION` and `ISC_WORLD_VERSION` unchanged. The
map: 17 units, 328 files, 84 dependencies (`detector` now uses `imaging`: the batch type). 10 commits, 7131c21 ..
ad588ae:

| Step | Commits | What |
|---|---|---|
| 1 | 7131c21, ec3b85e | `LiveScope`'s noise is a `detector::Camera` (`MakeLiveCamera`: the movie's maps on the live noise seed); the fix: its key holds all the camera's numbers |
| 2 | 2bb3347 | ctest `splat_d3d11` (`tests/d3d11/splat_d3d11_check.cpp`): the adapter's GPU splat + noise against the CPU for sCMOS and EMCCD, a hash of the frames kept per machine (`build/msvc/splat_d3d11.hash`), `--bench` |
| 3 | ceb0eab | `SplatD3D11` in two passes (one HLSL source compiled as `PASS` 1 and 2), `GpuSimulator::SetPixelBase` |
| 4 | 1bd1648, 8aede65, c89c26a | `SplatGpu.wgsl` in two passes (`//// common`, kernels `splat_expected` and `noise_frames`); `SplatGpuHost::ExpectedFrames` / `NoiseFrames` |
| - | 440449c | the fused kernels and their switches removed on both backends |
| 5 | 552171f | `imaging/ExpectedBatch.h`, `Imager::BeginBatch` / `EndBatch`, `Camera::Batch`, `gpu/SplatStages.*` (`gpu::BlinkSplatImager`, `gpu::SplatCamera`); `Render` has no GPU branch (`RenderBackends` picks the backends) |
| 6 | ad588ae | `wf_frame`, `PlaneGpuHost::RenderFrames` / `SetFrameStatic` and the frames part of the self-check and of ctest `wf_gpu_d3d11` removed; the HLSL regenerated (deletions only) |

- **Choices (the user's, 2026-12-16/17):** the adapter's D3D11 splat gets the minimum (two passes, the expected image
  kept on the GPU, the pixel base; the adapter drives it as before); the WebGPU splat becomes an imager and a camera
  in `gpu`; an opaque batch type in `imaging`; GPU frames byte for byte on this machine, a Windows ctest for the
  D3D11 splat; `wf_frame` goes with the frames part of its checks; `LiveScope`'s noise through `detector::Camera`
  now, the adapter's own direct noise calls in phase 7. Step 5: batch methods on `Imager`, `Camera::Batch`, a failed
  device batch replayed through the CPU imager inside the GPU imager (the rest of the movie on the CPU), both fused
  kernels removed. A batch without device blinks takes the CPU's noise, as before.
- **Where it differs from the plan:**
  - The expected image is not a buffer of its own: image formation writes the expected photons into the output
    buffer as float bits and the detector's pass rewrites them to ADU in place. No extra memory, the batch size as
    it was, and exact (the accumulated value was a 32-bit float already).
  - The adapter still drives its D3D11 splat itself (`MeanFieldScene()`, `SimplePlan()`, its own noise calls): only
    the WebGPU splat is behind `imaging::Imager` / `detector::Camera`. Phase 7 rewrites the noise chain.
  - `naga-cli` 30.0.2 (31.0.1 needs Rust 1.95, the machine has 1.89; the toolchain was left alone): it writes the
    committed HLSL. `gen_wf_gpu.mjs --check` compares without line ends (a CRLF checkout read "stale").
  - A WebGPU pipeline's auto layout holds only the buffers its kernel uses, so `noise_frames` has bindings of its own.
- **A bug of step 1, found by step 5's full gate** (ctest `cli_settings`: a replayed session 94.6 % of pixels
  identical, 95 % asked): the live camera was kept under a key of the maps' numbers alone, so a session that changed
  the exposure drew with the old dark counts. Fixed in ec3b85e. The lighter per-step gate runs no ctest: after a
  `LiveScope` change, ctest `cli_settings` and `live_scope` by hand.
- **Same frames:** ctest `splat_d3d11` on the hash kept from the fused shader (two passes = fused; a window of rows
  20-43 with its pixel base = those rows of the whole frames); `tests/web/viewer_gpu_splat.mjs` prints a hash of its
  GPU frames, the same before the phase and after every step (DNA-PAINT 54a77f9f, WideField eb5fd623).
- **Gates:** the lighter gate per step (cli build, golden scenes 99 / 99 bit for bit, the adapter pixel hash, the map
  check), the full gate on step 5 and at the end: native ctest 46 / 46 (113 s), golden scenes 99 / 99 (154 s), pixel
  hash equal on the first run, WASM ctest 20 / 20.
- **Phase-end checks, all pass:** `viewer_save.mjs` 44 s, the Linux server built in WSL (GCC), `server_check.mjs`
  11 s, `viewer_remote.mjs` 22 s, `test_history.py` 40 s, `test_sim.py` 17 s, `test_cellfield_stage.py` 79 s,
  `test_insiliscope.py` 202 s (the adapter's GPU 99.9963 % of pixels = the CPU, PALM 99.9988 %, as before);
  `viewer_gpu_live.mjs` 97 s (the module's WideField host through its self-check). **Not run:**
  `tests/web/wf_gpu_check.mjs` (headless Chromium has no adapter for it here; the installed Chrome refuses remote
  debugging by policy) and `tools/wine_wf_gpu_check.sh` (Linux, Wine).
- **Speed, two passes against fused** (measured with both in the code, before the fused kernels went):
  - D3D11 (`splat_d3d11_check --bench`, 32-frame batches, 128 / 256 / 512 px x 73 / 733 / 5874 emitters a frame, two
    runs): within -4.9 .. +1.2 % but for 128 px with 73 emitters, +3.8 % and +3.0 % (8.5 against 8.2 ms a batch, ~0.01
    ms a frame: the second dispatch's fixed cost). Reported to the user, who chose to remove the fused kernels.
  - WebGPU (`bench_gpu_splat.mjs --modes=paint`, 14 measurements each): minimum 587 against 576 ms, median 677
    against 713 ms: level.
- **Speed against the phase-5 end** (df36244's binaries kept in `build/gpu_base`; a machine at 25-73 % load from other
  programs): `run.py --bench` seven times each, alternately: cold, sum of the cases' medians 57.16 -> 56.25 s (-1.6 %),
  of their minima 51.50 -> 52.28 s (+1.5 %); warm 16.47 -> 16.27 s (-1.2 %) and 14.88 -> 12.73 s (-14.5 %).
  `live_bench` (60 frames, ms a frame, minimum over the runs): DNA-PAINT 512 px 85.6 -> 83.0, WideField 256 px 10.9
  -> 11.0, SIM2D 256 px over 12 alternating pairs 18.1 -> 17.4 (medians of the last 8 pairs 27.3 -> 27.8). The
  adapter (`tools/bench_live.py`, fps at 5 / 10 / 20 / 50 ms): dSTORM, DNA-PAINT, BrightField at the exposure's cap
  before and after; WideField 187 -> 192 at 5 ms, the cap else; CSLM 90.5 -> 133.5 at 5 ms; SIM 5.1 / 7.8 / 7.6 / 10.0
  -> 7.3 / 12.0 / 11.9 / 12.1; PALM read lower at 10-50 ms in the first run (99.8 / 46.2 / 19.9 -> 67.4 / 42.0 /
  17.8), so PALM alone was repeated three times per build, alternately: 20 and 50 ms at the cap for both, 10 ms 99.9
  / 76.8 / 100.0 against 100.0 / 93.3 / 91.0, 5 ms 143.9 / 180.1 / 193.6 against 150.2 / 169.0 / 174.7 -- one build's
  own runs differ more than the builds do. No slowdown to see.

## Context

The render engine sits inside the Micro-Manager adapter (`adapter/inSiliScope/Simulation/`, 98 files, flat, three
naming styles) and the world model in `core/`. One file (`ScopeMovie.cpp`, 11 090 lines) touches every part. The aim is
a clear chain of components, each a library that builds alone and can be used alone (C++ inside, a C ABI facade for
Python / MATLAB), in one folder.

Decisions already taken (2026-12-08):

- Components: 1 Light field, 2 Structure, 3 Photophysics, 4a Photon generation, 4b Field propagation (BrightField),
  5 Image formation, 6 Detector. Outside the chain: orchestrator, cache, base, GPU backend, side outputs.
- Bleaching stays a function of the light history (no per-frame feedback). API per movie, frames inside.
- Structure hands over four forms: emitter lists, density planes, uniform layers, refractive-index volume.
- Photophysics is split out of the core; it may link the structure library's C++ internals; the current core C ABI
  stays as a facade over both.
- Downstream libraries may use upstream types (image formation asks the light field for the CSLM spot).
- GPU is a backend of its own behind the same interfaces, data staying on the GPU between image formation and detector.
- Output changes (accepted, one re-freeze): shot noise drawn in image formation; dark current drawn separately in the
  detector; QE moves to the detector as a binomial draw per pixel with a per-pixel effective-QE map; the expected
  (noise-free) image and one image per source stay available as side outputs; ground-truth photon columns become
  photons at the sensor.
- One folder for all libraries (core included), files renamed to subject names, reorganise first (bit for bit) and
  change outputs last, `ScopeMovie` fully split in this plan.
- Scope: the engine only (`cli/`, `web/`, tests, tools change only where paths or build lists force it).

## Target layout

```
engine/
  base/          threads, timing, FFT, counter RNG, pcg4d, jsmath, CSV numbers, cache dir, memory report
  catalog/       shared data: spectra, dyes, filters, cameras, light presets (generated DyeLibraryData.inc)
  motion/        drift trajectory and walker
  lightfield/    1  beams, patterns, BFP maps, scanned spot, lamp/condenser, light records (dose)
  structure/     2  cells, microtubules, pores, lamina, origami, test target, beads, dye sites, density, index volume
  photophysics/  3  kinetics, schedules, clock map (core side + building it from the light records), bleach weights
  world_abi/     the existing C ABI (insiliscope.h, capi.cpp) over structure + photophysics; target insiliscope_core
  sample/        the engine's view of the world over that ABI: structure and kinetics queries, density planes, index volume (phase 4)
  photons/       4a excitation rate per dye state, photons per frame, bead / slide / imager emission
  fieldprop/     4b multislice propagation, exit fields per condenser source
  imaging/       5  PSF kernels, splat, plane convolution, emission filters, pinhole, layer collection, (shot noise)
    jvm/            PSFGenerator JNI backend + psfbridge-java (Windows, the GPL boundary; its own target)
  detector/      6  camera chain, per-pixel maps, EMCCD
  gpu/           D3D11 and WGSL backends, generated HLSL
  outputs/       ground truth, photon arrivals, voxelizer
  scope/         orchestrator: spec and options, setup, movie, live, strips, memory, presets, the cache object
```

- One CMake static library per folder (`isc_base`, `isc_lightfield`, ...); `insiliscope_sim` stays as an umbrella
  target that links them all, so `cli/` targets keep working. Include root is `engine/`, includes are written
  `"lightfield/Excitation.h"`, so a dependency is visible in the include line.
- Allowed dependencies (each may use those before it):
  `base < catalog, motion < lightfield, structure < photophysics < world_abi < sample < photons, fieldprop < imaging <
  detector < gpu < outputs < scope` (as built; `sample` came with phase 4). `tools/gen_engine_map.mjs` fails on any other include (next section).
- fp flags (`/fp:precise`, `-ffp-contract=off -fno-fast-math`) become PUBLIC on `isc_base`, so every library inherits
  them. The per-file AVX2 block moves into `engine/imaging/CMakeLists.txt` (source-file properties are per directory).
- The MSBuild project keeps listing sources (now `..\..\engine\...`), with include dir `..\..\engine`, and object files
  per source folder (two `Fiducials.cpp` and one flat `IntDir` collide today; one file has a manual object name).
- Adapter-only files stay in the adapter: `SharedStageState.h`. (`PsfResource.h` went to `engine/imaging/jvm/` in phase 2: `JvmPsf.cpp` reads it.)

## A map of the code that stays up to date

`tools/gen_engine_map.mjs [--check]`, in the style of the other generators (`gen_dye_library.mjs --check` etc.):

- Reads the real tree: every file under `engine/<library>/`, its first comment line (the file's one-line purpose),
  and every `#include "<library>/..."` in it. Nothing is hand-maintained.
- Writes `engine/README.md`: a Mermaid diagram of the libraries with an arrow per actual dependency (GitHub draws
  Mermaid in a README), then per library a table of its files with their one-line purpose and line count.
- Writes the same diagram as `docs/code-map.md` for the site (mkdocs-material draws Mermaid once
  `pymdownx.superfences` has the mermaid fence in `mkdocs.yml`), linked from `docs/extending.md` and `README.md`.
- Is also the dependency check: an include against the allowed order (below) is an error naming the file and line.
  This replaces the separate CMake check.
- CI job `viewer-js` (the light Node job) runs `--check`: it fails when the committed map differs from what the
  tree gives, so a moved, added or renamed file, or a new dependency, cannot land without the map.
- Runtime well under a second (a few hundred files, text only).

It is written in phase 0 against today's folders (one box per current folder, so the starting state is on record)
and follows every move from phase 2 on. A file without a first-line purpose comment is reported, so the moves also
give every file its one-line description.

## File map (today -> library, new name where it changes)

| Library | Files |
|---|---|
| base | `Parallel.h`, `Timing.h`, `MemoryReport.h`, `CacheDir.h`, `CsvNumber.*`, `Fft2d.*`, `FftRadix2.h`, `ChirpZ.h`, `SMLMCounterRng.h` -> `CounterRng.h`; from core: `rng`, `jsmath*`, `parallel` (-> `WorldPool`, the two pools stay separate) |
| catalog | `Spectra.*`, the data half of `DyeLibrary.*` -> `Catalog.*`, `DyeLibraryData.inc` |
| motion | `Drift.*` (trajectory, walker) |
| lightfield | `Excitation.*` (less the imager collection), `SimPattern.*`, `BfpExpr.*`, `BfpField.*`, `BfpMaps.*`, `ScanSpot.*` (less the pinhole) -> `ScanSpot.*`, `Illumination.*`, `SMLMBackground.*` -> `LegacyField.*`, the excitation half of `LightPath.*` -> `ExcitationPath.*`, the record half of `LightHistory.*` -> `LightRecords.*`, the lamp / condenser description from `BrightfieldRender` |
| structure | core, renamed by specimen (table below): the cell field's parts as `cell_*`, `origami*`, `fiducials`, `testtarget`, `blockstore`, `params`, the geometry half of `dyes` and `world`; engine: `SampleSource.*` -> `Sample.*` (structure queries), `WidefieldDyeGrid` / `WidefieldDyeTiles` -> `DensityPlanes.*`, the RI-volume part of `BrightfieldRender` -> `IndexVolume.*`, `ScopeGeometryJson` |
| photophysics | core: `clockmap.*`, the kinetics half of `dyes` (`Schedule`, `HazardWalk`, `Persistent*`) and of `world` (`EventsInMap`, `ContinuousInMap`, `MapState`, history slots); engine: `BlinkExpectation.*`, the clock-map half of `LightHistory.*` -> `ClockMapBuilder.*`, `MakeLabelPhysics` and kinetic env, clock helpers from `ScopeMovie.cpp` (4282-4479), `WidefieldPhotophysics` + the Chebyshev bleach coefficients, bead and slide survival (`LightPast*`) |
| world_abi | `core/include/insiliscope/*`, `capi.cpp`, `wasm_entry.cpp` |
| photons | `StatePhotophysics` / `StateSpectra`, `FiducialPhotophysics`, `GoldScatteringUm2`, `SlidePhotophysics`, `TestTargetPhotophysics` + densities, `ExcitePlaneFactor`, per-frame photon weights (`BlinkWeights`, `PopulationPhotons`) |
| fieldprop | `BrightfieldRender` 403-563 (propagator, `ExitField`) -> `Multislice.*` |
| imaging | `PsfGeneratorBridge.*` -> `PsfTypes.h` + `PsfKernelCache.*` + `KernelSplat.*`; `ZernikePsf.*`, `SMLMZernike.*` -> `ZernikeModes.*`, `SplatKernel.*`, `SplatSse2/Avx2`, `SMLMSimulation.*` -> `EmitterSplat.*`, `BinnedBlinks.*`, `WidefieldRender.*` (scene, FFT) -> `PlaneConvolution.*`, the detection half of `LightPath.*` -> `DetectionPath.*`, imager collection from `Excitation.cpp` 1098-1477 -> `LayerCollection.*`, pinhole from `ScanSpot.cpp` + `PinholeKernel` / `PinholePass` -> `Pinhole.*`, bead kernels / halo -> `BeadKernel.*`, `SlideFringes` + `SlideOtf`, BF pupil and focal imaging -> `TransmittedImage.*`, `DriftShift.cpp` -> `ImageShift.*`, `FootprintOf` / `*BoxPart` from `GroundTruth` |
| imaging/jvm | `PsfGeneratorBridge.cpp` 63-666 -> `JvmPsf.*`, `psfbridge-java/` |
| detector | `SMLMNoise.*` -> `Camera.*`, `NoiseSetup` / `SharedNoise`, `MakeScopeCamera`, `CameraPresetGain`, QE curve (phase 7) |
| gpu | `GpuSimD3D11.*` -> `SplatD3D11.*`, `WidefieldGpuD3D11.*`, `WidefieldGpuHost.*`, `SplatGpu.*`, `*.wgsl`, `WidefieldGpuHlsl.inc`; `GpuSplatEmitter` -> `imaging/SplatRecords.h` |
| outputs | `GroundTruth.*`, `PhotonArrivals.*`, `Voxelize.*` |
| scope | `ScopeMovie.*` -> `Spec.*`, `Options.cpp`, `Setup.*`, `Movie.*`, `Cache.*`, `Strips.cpp`, `MemoryEstimate.cpp`, `Prefetch.cpp`; `ScopeResolved.h`, `LiveScope.*`, `RenderPresets.h`, `MemoryBudget.*`, `BrightfieldLive.*` |

### Names inside `engine/structure/`

Every part of the cell-field specimen carries the `cell_` prefix, so a folder listing groups by specimen:

| Today (`core/src/`) | New | Holds |
|---|---|---|
| `cells.*` | `cell_outline.*` | cell shape, outline, nucleus |
| `packing.*` | `cell_packing.*` | placing the cells in the field |
| `cytomesh.*` | `cell_cytoplasm.*` | cytoplasm height mesh |
| `microtubules.*` | `cell_microtubules.*` | microtubules |
| `npcs.*` (pores) | `cell_pores.*` | nuclear pores, the envelope mesh |
| `npcs.*` (lamina part) | `cell_lamina.*` | nuclear lamina (cut out of `npcs.*`, functions unchanged) |
| `origami.*`, `origami_designs.*` | `origami.*`, `origami_designs.*` | nanorulers (already prefixed) |
| `testtarget.*` | `testtarget.*` | test specimen |
| `fiducials.*` | `beads.*` | fiducial beads (also ends the clash with the engine's `Fiducials.cpp`) |
| `dyes.*` (geometry half) | `dye_sites.*` | labelling: dye positions, linkage, orientation |
| `world.*` (geometry half) | `world.*` | the block walk and caches |

A structure added later follows the same rule (`cell_<name>.*` for a cell part). The golden-vector tools, the
`world_checks` includes and `tools/gen_origami_designs.mjs` follow the new names in the same commit.

## Phase 7 results (2026-12-18)

The one phase that changes outputs: every noisy frame, once (spec/ALGORITHM.md "Photons at the sensor, then the
detector", spec/PORT.md 39). `ISC_ABI_VERSION`, `ISC_WORLD_VERSION` and `spec/golden` did not move.

| Step | Commit | What |
|---|---|---|
| 1 | 4f48526, a57f398 | ctest `noise_stats` (`cli/noise_stats_check.cpp`): a flat field's mean and variance per camera type, 6 light levels x 3 QEs, and the chain's properties; passes on the old chain and on the new |
| 2 | d5ff5ee | the CPU chain: `imaging/ShotNoise.*` `DrawShotNoise`, `ApplyDetectorChain` (binomial QE, dark and CIC as draws of their own), `CounterBinomial`, `Camera::FrameInPlace` / `FrameOf` |
| 3 | cf2aa87 | the same draws in `SplatD3D11`'s HLSL and `SplatGpu.wgsl`; the binomial and the dark draw as two statements |
| 4 | fd22da8 | each light term's quantum efficiency; the photons at the sensor beside the electrons (`Impl::Term`, `TermsEnd`, `TermQes`) |
| 5 | 68cf6d1 | hosts get both images: `onPhotons(f, photons, electrons)`, `ScopePhotonSink`; `LiveScope` on `FrameOf` |
| 6 | 08fea7d | the test specimen's densities solved on the photons at the sensor |
| 7 | 157a2ac | `insiliscope_cli --sources-out`: one image per light source (`onSource`) |
| 8 | 3d995fe | the WebGPU splat keeps the QE per pixel on the device (`SplatGpuHost::SetKernelQe`, `Imager::EndBatch(..., sensor)`) |
| 9 | 9bcb3f8 | the D3D11 splat the same (`GpuSimulator::SetLightQe`); the adapter's seven noise calls through `detector::MakeCameraOver` |
| 10 | 1880d60, 3a2749e | ground truth and photon arrivals as photons at the sensor; `electrons_detected` columns; `GtTerm` |
| 11 | 9b05c72 | `tests/golden_scenes/ref` and `tools/adapter_pixel_hash_ref.txt` re-frozen |

- **The user's choices (2026-12-18):** the binomial exact to a mean of 60 and a rounded normal beyond; a second
  device value so the GPU makes the CPU's draws; hosts get the expected photons at the sensor with the electrons
  beside; the thresholds `blink-min-photons` and the ground truth's core stay in detected electrons; ground-truth
  columns keep their names with `electrons_detected` added; the photon arrivals are photons at the sensor without
  dark counts; the test specimen's densities on sensor photons; one image per source as a cli probe only; the
  adapter's noise through `detector::Camera`; one QE per light term of several colours.
- **Differs from the plan.** (a) Image formation does not accumulate a second image term by term: the electron image
  is made as before (every noise-free output bit for bit until the hand-over changed) and the photons at the
  sensor come from it by a telescoping sum, one pass per change of QE. (b) The sources do not "stop folding the QE
  into `detectedPerSec`": the detected rates stay, each term also carries its q. (c) No "stage index in the key":
  image formation draws on `seed ^ "SHOT"`, the detector on `seed`. (d) The second GPU value lives in the output
  buffer's second half, no new binding. (e) The thresholds were not restated in sensor photons (the user's 4b).
- **The plan's finding "`SceneSettings.cpp` computes the background without the QE"** is no bug (phase 1 found the
  value is overwritten before its only reader); nothing to fix here.
- **Two bugs of my own, found by the checks.** The CPU's binomial and dark draws were one expression and MSVC drew
  the dark first (ctest `splat_d3d11`: 15 % of the pixels equal; fixed in cf2aa87). The light under a blink was
  stepped at the blink terms too, which a run that drops the frames skips: the viewer's `localizations.csv` was a
  few float roundings off the cli's (`viewer_save.mjs`; fixed in 3a2749e).
- **Statistics:** `noise_stats` within 5 standard errors on both chains; against the phase-6 cli, 96 px DNA-PAINT /
  WideField / beads / slide / EMCCD movies agree in the mean to 0.012 % and in the temporal variance to 0.996-1.006.
- **GPU = CPU:** WebGPU 99.95 % (DNA-PAINT) and 100 % (WideField) of the pixels; D3D11 99.997 % (sCMOS) / 99.993 %
  (EMCCD), 100 % with the light's own QE per pixel, a window with its pixel base = the whole frames' rows; the
  adapter's GPU 99.997 % (`test_insiliscope.py`).
- **Checks on the final code, all pass:** native ctest 47 / 47 (94 s), WASM ctest 20 / 20, golden scenes 99 / 99 on
  the new references (160 s), the adapter pixel hash (2 of 3 runs; `dstorm-ixon` flipped once, as it does under
  load), the Linux (GCC) build in WSL, `server_check` 12 s, `viewer_remote` 28 s, `gt_unit` 14 s, `viewer_save`
  50 s, `viewer_mda` 25 s, `viewer_gpu_splat` 27 s, `viewer_gpu_live` 84 s, `viewer_live_record` 28 s,
  `settings_unit`, `strips_unit`, `mda_unit`, `mm_config_check`, `bf_split_check`; `test_history.py` 51 s,
  `test_sim.py` 21 s, `test_specimens.py` 64 s, `test_fiducials.py` 7 s, `test_cellfield_stage.py` 93 s,
  `test_insiliscope.py` 261 s. Not run: `tests/web/wf_gpu_check.mjs` (no adapter in headless Chromium here).
- **Speed against the phase-5 end build (`build\gpu_base`; seven alternating benchmark pairs, load 17-27 %): the
  new chain costs time, past the 3 % rule, reported to the user.** Movies: cold sum of medians 46.35 -> 49.00 s
  (+5.7 %), of minima 44.12 -> 45.45 s (+3.0 %); warm 9.93 -> 10.28 s (+3.6 %), minima 9.01 -> 9.22 s (+2.4 %).
  Live frames, best of four: DNA-PAINT 512 px 50.1 -> 55.6 ms (medians 51.6 -> 57.8), WideField 256 px 11.0 -> 12.0
  ms, SIM2D 256 px 20.3 -> 20.6 ms. The adapter's live frame rates (`bench_live.py`): at the exposure's cap as
  before, the uncapped cases level or faster. The cost is three draws per pixel in place of one, plus the second
  image. **Accepted by the user (2026-12-18)**; not profiled further.

## Phase 8 results (2026-12-18)

Four libraries with a C ABI of their own, each a shared library, and a Python example per facade. No engine source
changed: every output as it was.

| Step | Commit | What |
|---|---|---|
| 1 | f5c81e2 | `isc_engine_capi` (engine/CMakeLists.txt): a library's C ABI as the shared library `insiliscope_<name>`; `insiliscope_lightfield` (`lightfield.h`, `capi.cpp`); `examples/python/excitation_section.py` |
| 2 | 604b558 | `insiliscope_imaging`: the PSF z stack (`imaging.h`); `psf_stack.py` |
| 3 | 651a7bf | `insiliscope_detector`: a camera frame from a photon image (`detector.h`); `noisy_frame.py` |
| 4 | this commit | `insiliscope_world`: the world ABI (`insiliscope.h`) as a shared library; `dye_sites.py`, `blink_events.py`; `docs/libraries.md`; CI |

- **The user's choices (2026-12-18, "All first"):** the five facades the plan names; structure and photophysics
  reuse the world ABI (no second one); one shared library per facade; settings by name and number in the world
  ABI's style, no spec text; one ctypes + NumPy example per facade, each a ctest and run in the Linux CI job;
  `engine/<library>/include/insiliscope/<library>.h` + `capi.cpp`, functions `isc_<library>_...`, an ABI version
  each.
- **Differs from the plan.** No `capi/` folder per library: `capi.cpp` beside the sources and the header under
  `include/insiliscope/`, as `world_abi` has it. Four shared libraries for five examples (dye sites and blink
  events are both the world's). The imaging facade offers the engine's C++ model only (GibsonLanniZernike): the
  PSFGenerator models stay out, so every shared library is BSD-3-Clause.
- **What the examples check (Windows, MSVC):** TIRF's decay depth 154 nm at 640 nm and u 1.03, SIM2D's fringe period
  from a section's Fourier peak 200 nm against 203 nm reported; PSF planes sum to 1, FWHM 243 nm against 0.51 lambda
  / NA = 240 nm, astigmatism turns the long axis through focus; an sCMOS flat field's mean 428.04 ADU and variance
  665.5 against 428.00 and 665.1, an EMCCD's variance / mean 2.00; nanoruler spots 80.2 nm apart, the same window
  the same dyes bit for bit, a part of a window the whole's dyes; a uniform dose map = the window query bit for bit,
  half the light the same 3007 blinks at twice the times, dyes outside the light frozen.
- **Found:** a clock grid falls to 0 over one cell beyond its outer nodes (the nodes outside count as 0); the
  header said "0 beyond them". The comment is corrected, the behaviour untouched.
- **Checks:** the full gate on the last step: native ctest 52 / 52 (101 s; the five `example_*` among them, ~0.5 s
  each), golden scenes 99 / 99 bit for bit (199 s), the adapter pixel hash equal on the first run, WASM ctest
  20 / 20, the web module's bytes unchanged (`embed --check`), the map check. Linux (GCC, WSL): the server and the
  four shared libraries build (95 s) and load, the light field gives MSVC's numbers and exports its 8 C functions
  only, `server_check.mjs` passes on the server rebuilt as position-independent code (8.4 s). **Not run there:**
  the example scripts (WSL has no NumPy); CI's Linux job installs `python3-numpy` and fails unless five ran, a
  step not yet run (nothing is pushed).
- **Open:** the shared libraries are build targets only, not release assets; no MATLAB example; the facades cover
  what the plan named (no structured-light BFP maps or CSLM in the light field's settings, no splat in imaging).

## Phases

Every phase is on one branch (`engine-libraries`, cut from `main` at 0d3bfca or later: `mt-footprint-starts` is
merged, PR 57), a commit per step, and ends with the gate below. Phases 1-6 keep every output bit for bit.

**Gate after each step:** `ctest` native and WASM, `python tests/golden_scenes/run.py` (99 cases exact, ~2-3 min),
`node tools/embed_web_module.mjs --check`, `node tools/gen_engine_map.mjs --check`, the MSBuild DLL + `python tools/adapter_pixel_hash.py` (quiet machine),
and speed: `run.py --bench` and `live_bench` against the phase-0 numbers; more than 3 % slower stops the step.

### 0. Baseline
Record the speed numbers and confirm every check passes on the starting commit. Write `tools/gen_engine_map.mjs`
(the map and the dependency check), generate the first map of today's folders, add its `--check` to CI.

### 1. Untangle headers in place (no file moves)
Break every include that points upstream, so the later moves are only moves:
- `PsfGeneratorBridge.h` -> `PsfTypes.h` (types), kernel cache + splat, JVM backend; ends the `ZernikePsf` cycle.
- `BlinkEvent` out of `SMLMSimulation.h` (ends `SampleSource.h -> SMLMSimulation.h`); `GpuSplatEmitter` into its own
  header; `SimulationParams` split into camera, imaging and drift parts.
- `LightHistory` off `ScopeMovie.h`: `ScopeSpec`, `KineticEnv` and the spec readers (`ScopeExcitationSpec`,
  `ScopeKineticEnv`, `ScopeSampleLines`, `ScopeEnvLabels`, ...) move to a spec header and per-component adapter files.
- `DyeLibrary` / `LightPath` cycle: catalog data below, `LightPath` types above it.
- `Drift.h` loses the image-shift helpers; `Fiducials.cpp` loses `GroundTruth.h` (`PlaneBoxPart` moves).
- The three hand-declared core symbols (`isc::QueryTimesOut`, `WorldMemoryOut`, `SetWorldThreads`) get a header.

### 2. Create `engine/` and move the clean libraries, bottom-up
Order: base, catalog, motion, detector, gpu, outputs, then the clean files of lightfield and imaging. Per library:
`git mv` with the new names, its `CMakeLists.txt`, and in the same commit every list that names the files:
`cli/CMakeLists.txt` (`ISC_SIM_SRC` shrinks to the umbrella), `inSiliScope.vcxproj` + `.filters` (also adds the files
missing from them today), `tools/build_adapter_linux.sh`, `tools/wine_wf_gpu_check.sh`, `tools/fft_bench`, the
generators that write into the folders (`gen_dye_library.mjs`, `gen_wf_gpu.mjs`, `embed_web_module.mjs`), CI
(`build-dll.yml` jar paths, `pages.yml` path filters), `.gitignore`, `inSiliScope.rc`, `make_cellfield_block.mjs`'s
dirty check, and the docs (`CLAUDE.md`, `README.md`, `BUILDING.md`, `spec/PORT.md`, `docs/extending.md`,
`THIRD_PARTY_NOTICES.md`).

### 3. Core -> structure + photophysics + world_abi
- `git mv core/` into `engine/structure/` and `engine/world_abi/`; `rng`, `jsmath`, `parallel` to base.
- Split `World`: geometry, dye generation, the block walk (`ForEachDyeBlock`, `WalkMemo`, caps, assets) stay in
  `structure::World`. Schedules, history, clock map and `MapState` become `photophysics::Kinetics`, holding its state
  in a sidecar per dye block (a slot on the block, so the LRU and eviction stay as they are) and entering the walk
  through the existing `BlockNeeds` / `BlockPrep` callbacks. `Label` splits into labelling fields (structure) and
  kinetic fields (photophysics); `isc_world_set_label` keeps its vector and feeds both.
- The draws depend only on `(h1, K(), N())` of the stored dye, so nothing moves; `golden_vectors` and
  `world_checks.*` are the proof. `ISC_ABI_VERSION` and `ISC_WORLD_VERSION` unchanged.
- `tests/parity` white-box includes and the vcxproj core list follow.

### 4. Split the mixed files along the component lines
One file per commit, each a cut-and-paste into two or three files with the functions unchanged:
`Excitation` (imager collection -> imaging), `ScanSpot` (pinhole -> imaging), `LightHistory` (records -> lightfield,
clock-map building -> photophysics), `LightPath` (excitation / detection / QE), `DyeLibrary` (catalog / photophysics /
photons / detector), `WidefieldRender` (density planes / photophysics / convolution / async cache),
`BrightfieldRender` (index volume / multislice / transmitted image), `Fiducials`, `Slide`, `SampleSource`
(structure queries / photophysics queries).

### 5. Split `ScopeMovie`
a. Move the ~20 clean sections to their libraries (options and spec, noise memo, camera, light presets, test target,
   beams and excitation spec, label physics, PSF requests, pinhole kernels, dye index, slide OTF, clock helpers,
   splat units, background map cache, BrightField glue, geometry JSON, memory estimate, prefetch, strips).
b. Global state -> one `scope::Context` handed to each library: the movie cache, kernel memo, background-map cache,
   dye-index prefetch, async basis, GPU hosts, PSF hook. Each library owns its cache type and its shutdown; the
   context owns the instances and the shutdown order. A default process-wide context keeps today's entry points.
c. The stage interfaces (C++), each produced by one library and consumed by the next:
   - `lightfield::LightField` (`At`, `MeanAt`, `PlaneMean`, `SetFrame`, `Spot`) and `LightRecords`.
   - `structure::Sample` forms: `EmitterBlocks`, `DensityPlanes`, `UniformLayers`, `IndexVolume`, `Beads`.
   - `photophysics::States`: blink events per group, continuous windows, plane weights over time, bead / layer
     survival.
   - `photons::Emission`: per frame, photons per emitter, weights per density plane, columns per layer.
   - `fieldprop::ExitFields`.
   - `imaging::Imager`: kernels, splat / binned / convolution, detection path, pinhole -> expected image per source.
   - `detector::Camera`: expected image -> frame.
d. `Group`, `Population`, `MeanFieldNode`, `MapEntriesFor`, `Survey`, `BuildMeanFieldNode`, `AdvanceAcc`,
   `MakeScopeSetup`, `EstimateScopeMemory`, `RenderScopePhotons` are each cut into their per-component parts.
e. `FluorescenceMovie::Begin` and `::Render` become `scope::Movie`: the frame loop, the order in which light terms
   are summed (kept exactly: it is the output's summation order), batches, progress. Every computation is a call
   into a library. One sub-phase of Begin / one term of Render per commit, gate after each.

### 6. GPU as a backend
`gpu::` implements the imaging and detector interfaces. The fused splat + noise shaders are cut into two passes with
the expected image kept in a GPU buffer between them (no read-back). Measure against the fused path; if a backend
loses more than 3 %, report before going on. `wf_frame` (no production caller) is removed; the D3D11 splat's noise
pass gains the pixel base.

### 7. Output changes (one deliberate re-freeze)
- Image formation accumulates two images per frame: expected photons at the sensor, and expected x QE of each
  source's spectrum (QE curve from the catalog). It draws the shot noise (Poisson) and hands over counts, the
  effective-QE map (ratio of the two), and as side outputs the expected image and, on request, one image per source.
- Detector: binomial draw per pixel with the map, a separate Poisson draw of the dark current (and CIC), then read
  noise, gain, offset, EMCCD register as now.
- Each stage draws from its own counter stream (a stage index in the key), so strips = whole, live = movie and
  serial = parallel still hold.
- Dyes, beads, slide, imager, background, test target stop folding the QE into `detectedPerSec`; the lamp becomes one
  more source with its own spectrum weight. The adapter's `SceneSettings.cpp` background (QE missing today) goes
  through the same path.
- The same change in `SplatD3D11` HLSL, `SplatGpu.wgsl`, and the regenerated web module.
- Ground truth and photon arrivals: columns are photons at the sensor; `README.txt` and `docs/ground-truth.md` say so.
  `blink-min-photons`, `gt-min` thresholds: restated in sensor photons (values kept unless you say otherwise).
- Re-freeze `tests/golden_scenes/ref`, `tools/adapter_pixel_hash_ref.txt`; update `spec/ALGORITHM.md`,
  `spec/PORT.md`, `docs/physics/camera.md`, gallery texts. `ISC_WORLD_VERSION` unchanged (no cell moves).

### 8. C ABI facades and standalone use
A `capi/` per library in the core's style (opaque handles, caller buffers with two-call sizing, `-1` on error, no
exceptions across), shared-library targets, and one short Python (ctypes) example per library as its test:
an excitation section, dye sites, blink events from a dose, a PSF stack, a noisy frame from a photon image.

## Verification

- Bit for bit (phases 1-6): the gate above; in addition after phases 3 and 5 the browser checks
  `tests/web/viewer_save.mjs`, `viewer_remote.mjs`, `tests/remote/server_check.mjs`, and the MM smoke tests
  (`test_insiliscope.py`, `test_cellfield_stage.py`, `test_history.py`, `test_sim.py`). Each run is under 5 minutes.
- Speed: `tests/golden_scenes/run.py --bench`, `live_bench`, `tools/bench_live.py`; numbers reported per phase.
- Phase 7: statistical checks replace the exact ones before the re-freeze: mean and variance of a flat field per
  camera type against the old chain, GPU vs CPU agreement, strips = whole, then freeze.
- Phase 8: each example runs against the built shared library in CI.

## Found on the way, fixed in this plan

| Finding | Fix | When |
|---|---|---|
| `tools/make_cellfield_block.mjs` sets labels for 4 structures; the core has 5 | The script reads `ISC_STRUCT_COUNT` from `insiliscope.h` instead of a number of its own | Phase 0, own commit |
| `isc_dye_details_in_window` is missing from `ISC_EXPORTS`; the header's ABI history stops at 21 | Add the export (the viewer module already keeps it through `ISC_API`); add the ABI 22 entry (the test specimen) to the history comment; regenerate the web module | Phase 0, own commit |
| The three build lists disagree (`LiveScope.cpp` not in MSBuild, 5 engine and 5 core headers not in the vcxproj, 8 files missing from the filters) | Phase 2 writes the lists anew as the files move. To keep them equal after that, `gen_engine_map.mjs --check` also compares CMake's sources, the vcxproj and its filters against the tree, with the intended differences written down in the script (the JVM backend and D3D11 files per platform, `wasm_entry.cpp`, `jsmath_std.cpp`) | Phases 0 (check, reporting only) and 2 (lists equal, check enforced) |
| `Registry/SceneSettings.cpp:41` computes the background without the QE; the cli applies it | First establish whether any adapter path still reads that value (the fluorescence goes through the engine's own setup). If none does, remove the dead field in phase 1 (no output moves). If one does, it is an output change and is fixed in phase 7, where the background becomes one more source with its own QE weight | Phase 1 or 7, reported which |
| `WidefieldGpu.wgsl` `wf_frame` and `WidefieldGpuHost::RenderFrames` have no production caller | Removed in phase 6 with their self-check and the d3d11 test's use, the HLSL regenerated: one copy fewer of the noise to keep in step in phase 7 | Phase 6 |
| `GpuSimD3D11` noise has no pixel base (no strips), unlike `SplatGpu.wgsl` | Gains the pixel base when its noise pass is separated | Phase 6 |
| `PackingFingerprint` skips a `label` prefix no parameter has | Left as it is: harmless, and the fingerprint keys the on-disk block caches | - |
