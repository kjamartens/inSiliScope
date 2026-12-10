# Micro-Manager devices and property tiers

How the inSiliScope Micro-Manager adapter is divided into devices, which tier each property gets, and how to add new
inputs, targets, specimens, light sources and devices. **Follow it when you add or move anything in
`adapter/inSiliScope/`**; change this file in the same commit when a rule changes.

## 1. The model: a microscope, layer by layer

The adapter is one MM **hub** (`inSiliScope`) with **peripherals**. Each peripheral is a component a microscopist
recognises, and owns the settings of that component, nothing else:

```
specimen -> targets -> labels -> fluorophores -> excitation light -> objective -> emission path -> filters -> camera
            (SampleHolder mounts one specimen)                       (+ transmitted lamp)
Renderer: how the images are computed (numerics only)     Hub: session state (seed, Detail) and the shared settings
```

| Device | MM type | Owns | Must not own |
|---|---|---|---|
| `inSiliScope` (hub) | Hub | pre-init `Detail`, `RandomSeed`; the settings (`Registry/SceneState`), the stage state, cross-device couplings | anything a user tunes during a session |
| `Camera` | Camera | the sensor (noise chain, QE curve, sensor pixel, bit depth), exposure, binning, the sensor size `SensorWidthPx` x `SensorHeightPx` (16..4096 each, set any time but during an acquisition; refused when its memory estimate exceeds the PC's budget), acquisition | optics, specimen, render numerics |
| `XYStage`, `ZStage` | XYStage, Stage | commanded motion (position, speed, settle, limits, z sequences) | drift (that is the sample's) |
| `Objective` | State (turret) | the detection pupil: NA, immersion, magnification, aberrations (Zernike), the PSF kernel's extent | the emission magnification, the mask of a relay |
| `EmissionPath` | Magnifier | magnification between objective and camera (tube lens / relay); MM divides the pixel size by it | |
| `FilterCube` | State | a *combination*: one (excitation filter,) dichroic, emission filter choice | the filters' own data |
| `ExcitationFilter`, `Dichroic`, `EmissionFilter` (Advanced) | State (wheels) | one filter each (`None` is a position of each); their Custom edges | |
| `Lasers` | Shutter | excitation: line powers, beam profile, geometry, the light preset; its shutter = the epi light (the custom line is cli/viewer only) | filters |
| `TransmittedLamp` | Shutter | transmitted light: intensity, condenser NA, wavelength; its shutter = the BrightField light | |
| `SampleHolder` | State | which specimen is mounted (its positions: `data/specimens.json`, engine option `specimen`); what belongs to the sample whatever it is: drift, background, the medium of the PSF | a specimen's geometry |
| `CellField` | Generic | the cell field's geometry and optics (indices), its targets' labelling (`Microtubules_Label`: which dye, how dense) | photophysics of a dye |
| `Nanorulers` | Generic | the DNA-origami nanorulers: design, density, strands per spot, bending (persistence length), landing; their target's labelling (`Docking_Label`) | photophysics of a dye |
| `Fiducials` | Generic | fiducial beads on whatever specimen is mounted (an overlay, 2026-10-23; the bead sample's only settings, 2026-10-30): bead type, density, height (coverslip / on top / in a gel layer; no "on top" on the bead sample), aggregation (clumps); Advanced: diameter (a type's pick sets its product size) and its spread, the gel's thickness, the beads' PSF z range; Expert: bleach half-time, brightness, the filters' blocking floor for gold's scattered laser light, the beads beyond their PSF stack (a growing blur or none) | the specimen; the light path |
| `Fluorophores` | Generic | the dyes: the experiment's label `Mode`, the targets' photophysics readouts, custom dyes (Expert) | which target is labelled |
| `Renderer` | Generic | numerics and machinery: `Quality`, PSF model/oversampling/interp, mean-field limits, BrightField sampling, bead clumps as one bead, GPU, caches, debugging | physics |

The imaging follows the light: the open shutters decide what a frame shows (epi light: fluorescence; lamp alone:
BrightField; none: a dark frame). There is no modality setting.

## 2. Where a new input goes

Answer in this order; **the first yes wins**:

1. Does it only change accuracy or speed, not the modelled physics (sampling, oversampling, caches, GPU, a numerical
   tolerance, a debug switch)? **Renderer** (usually Expert; one Basic knob: `Quality`).
2. Is it set once per session and needs a reload (seed, the tier)? **Hub, pre-init**.
3. Does it belong to the sample whatever the specimen is (drift, mounting medium, background autofluorescence,
   coverslip)? **SampleHolder**.
4. Is it the geometry of one specimen type? **That specimen's device** (e.g. `CellField`). Of one labelled structure
   (a target) in it? The target's rows, made by the per-target helper (section 4).
5. Is it a dye's photophysics or the labelling mode / buffer? **Fluorophores**.
6. Which dye sits on which target, and how densely? **The target's label rows** on its specimen.
7. Excitation light? **Lasers** (or a new epi light source, section 5).
8. Transmitted light? **TransmittedLamp**.
9. The detection pupil (NA, immersion, aberrations, kernel extent)? **Objective**.
10. Magnification after the objective? **EmissionPath**.
11. Spectral filtering? The **filter wheel** of that filter; the **FilterCube** combines them.
12. The sensor or the acquisition? **Camera**.
13. Commanded motion? **XYStage / ZStage**.

Still unsure: it probably needs a new device (section 3) or is not a user setting at all (a constant in the engine).

## 3. When to add a device

Add a device when **one** of these holds:

- it is a separate physical component a microscopist would control on its own (a wheel, a shutter, a turret, a light
  source, a focus lock);
- it needs a different MM device type to use MM features (config groups and channels: State; autoshutter: Shutter;
  pixel calibration: Magnifier; hardware sequencing: Stage/State);
- it is a new specimen type (one device per specimen, section 4).

**Do not** add a device to split a long property list, for a new target in an existing specimen, or for a new option
of an existing component. A new device needs, in one commit: its class (`Devices/`), an entry in
`isc::Peripherals()` (`InSiliScopeHub.cpp`: name, description, **device tier**), `CreateDevice` / `RegisterDevice`
(`InSiliScopeModule.cpp`), its registry rows, `inSiliScope.vcxproj(.filters)`, the config generator, the docs, and
`tools/isc_mm.py`'s device list.

## 4. Specimens and targets

- One **specimen** device per kind of sample with settings of its own (`CellField`, `Nanorulers` (DNA-origami rods,
  2026-10-12)); the bead sample (`Beads`, 2026-10-30: a bare coverslip with only the fiducial beads) has none, its
  settings are the `Fiducials` overlay's, and mounting it with `Fiducials.DensityPerUm2` 0 sets its density (0.3 /um^2,
  `data/specimens.json` `fiducials`); the fluorescent slide (`Slide`, 2026-10-30: a uniform dye layer) has its
  device `FluorescentSlide` (thickness, dye, concentration, bleach half-time; changing them is not a new world); the
  test specimen (`TestTarget`, 2026-11-30: a chrome-on-glass target) has its device `TestTarget` (`Polarity` Basic, its
  `Chrome_*` label rows, `SiteSpacingNm` Advanced; a polarity or spacing change is a new world).
  `SampleHolder` mounts exactly one (`InSiliScopeHub::MountSpecimen`: the engine
  option `specimen`); optional **overlays** (fiducial beads: the `Fiducials` device, 2026-10-23; later autofluorescence) add on top: not a
  new world (the illumination history stays), the same bead field on every specimen. Specimens do not overlap in
  space: one is mounted at a time. Mounting another is a new world (`BuildSampleSettings` carries the specimen and,
  while it is mounted, its params): the illumination history and the drift start afresh; the ZStage stays where it is
  (the nanorulers' dyes sit ~0.02 um above the coverslip, the cell field's start focus is 0.5 um). Every specimen's
  device and rows exist whichever is mounted; only the mounted one's labels render.
- A specimen has **targets**: its labelled structures (CellField: `Microtubules`, `NuclearPores` (2026-10-12);
  Nanorulers: `Docking` (the docking strands); later DNA, actin). The
  registry is `data/specimens.json` (specimens, their targets, each target's option prefix and core structure) plus
  `typicalLabels` in `data/dyes/library.json` (each target's usual dye and labelling % per mode, with references);
  `tools/gen_dye_library.mjs` builds both into the C++ (`TargetAt`, `SpecimenAt`) and the JS (`DYE_DATA.specimens`,
  `typicalLabels`) for the engine, the viewer and this adapter.
- Each target gets the same label rows (Basic `<Target>_Mode` and `<Target>_Label`: Typical, a dye with data in the
  mode, or None (unlabelled); both Advanced for a target off by default, `defaultDye` None: the nuclear lamina, whose
  `_Label` starts at None); Advanced `_LabelingPct`, `_ImagerNanoMol` (the DNA-PAINT imager concentration in
  nanomolar) and, for a target with a linkage model, `_Binder` (a linkage preset); Expert `_BinderNm`, `_BinderFlexNm`,
  `_LinkerMinNm`, `_LinkerMaxNm` (-1 = the preset's), `_Orientation`, ...), made by `AddTargetLabelRows()` /
  `AddTargetOrientRows()` in the registry on the specimen's device, and its readouts on `Fluorophores`
  (`<Target>_EffectiveDye`, `_DetectedPct`, `_EmissionNm`, `_PhotonsPerSecOn`: `AddTargetReadoutRows()`), so a new
  target is a registry entry, not new code. `<Target>` is the target's row name (`ScopeTargetRow`: the id
  capitalised, `NuclearPores` for `npcs`). A label change of a target (`InSiliScopeHub::LoadTargetDye`) sets its
  labelling suggestion; the camera's mode gain follows the mounted specimen's first target, the light preset (`Auto`)
  every labelled target of the mounted specimen. The photophysics is shared: every target's label goes through the same
  dye library and `ScopeStructureDye` / `MakeLabelPhysics`, whatever the specimen.
- **The label model (2026-10-12).** Each target has its own mode (`<Target>_Mode`, engine `<prefix>-mode`); there is
  no experiment-wide mode any more (`Fluorophores.Mode` is gone; the engine's `mode` is only the fallback for
  `<prefix>-mode = -2`). `<Target>_Label` offers `Typical` (`<prefix>-dye = -1`: the target's typical dye in that
  mode), every dye with data in the mode and `None` (the target unlabelled: no dyes, no imager background); a mode
  change rebuilds the list (`InSiliScopeHub::TargetModeChanged`) and turns a label the new mode lacks into Typical.
  `Lasers.Preset` `Auto` (the default) combines the light presets of the mounted specimen's labelled targets (each
  laser at its largest power among them; where their filters differ, the multi-band cube
  `ChromaZT405-488-561-640rpc+ChromaZET405-488-561-640m`), recomputed on every label or mode change.
- The geometry of a new specimen or target lives in `engine/structure/` behind the C ABI, so the viewer, the cli and webSMLM get
  it too. The adapter never generates geometry of its own.

## 5. Light sources

A light source is a Shutter device; its open state is part of every frame (`SetLight` on the hub). Today: `Lasers`
(epi: fluorescence) and `TransmittedLamp` (BrightField). A frame with both open sums them (from the shutter commit
on), with none open is dark. A new source (an epi LED, a second laser bank) is a new Shutter device and an engine
option `light-<name>`; never a modality switch.

The lasers' geometry is a property of `Lasers`, not a source (2026-10-13, spec/PORT.md 22): `BfpPosition` (Basic, engine
`illum-bfp`) is the spot's place in the back focal plane, 0 = epi, 1 = the critical angle (between: HILO, above: TIRF,
beyond NA / `SampleHolder.MediumIndex`: clipped, no light), with the beam's `IlluminationProfile` / `IlluminationFwhmPct`
(engine options too) and the read-only `IlluminationRegime` / `IlluminationDepthNm` (Advanced). `Lasers.Preset` picked
sets `BfpPosition` (DNA-PAINT HILO, the nanorulers TIRF, else epi); since 2026-11-05 (the user's choice) a dye or mode
pick (a channel preset) or the slide's dye applies the Auto preset's lasers and filters only (`ApplyLightPreset(id,
false)`), and a mount leaves it too: only `BfpPosition`, `Lasers.Preset`, the group `Illumination` and a `Lasers.Pattern`
pick move it. The shipped configs' group `Illumination` (Epi / HILO / TIRF) is its dropdown and `BfpPosition` its field
(Advanced and Expert configs only); neither is in the Startup group (a fresh hub starts at the default labels' Auto
preset's: HILO).
The light history keeps the exact dose at every place and height (`engine/lightfield/LightRecords.h`, 2026-10-16, spec/PORT.md 23), so
light that reached only the bottom of a cell leaves the dyes above it fresh, and the bleached area has the beam's soft
edge.

## 6. Tiers

Every property and every device has a tier. The hub's pre-init `Detail` (Basic / Advanced / Expert) decides which
rows exist in a session; a row above it is never created and its setting keeps its default.

| Tier | Rule | Examples |
|---|---|---|
| **Basic** | What a microscopist changes at the instrument during a session to get the image they want. **At most 40 Basic properties over all devices** (`tools/test_insiliscope.py` checks it; 38 until later on 2026-11-30, when the test specimen's only target, the chrome, got its `Chrome_Label` and `Chrome_Mode` at Basic as every specimen's labels are (Advanced, its single molecules could not be reached at the viewer's Basic level); 37 until 2026-11-30, when the test specimen's `TestTarget.Polarity` came in: which of the two targets (R1L1S1P or R1L1S1N) is on the stage, a choice made at the instrument like the specimen itself; 35 until 2026-11-18, when the camera size became two post-init rows, `Camera.SensorWidthPx` and `SensorHeightPx` (the FOV, already a Basic thing here, was the pre-init `FovSize`, which the count did not see); 30 until 2026-10-30, when the fluorescent slide's four rows (its dye, thickness, concentration and bleach half-time: what one sets at the slide) and `Lasers.Pattern` -- the structured-illumination type a microscopist switches during a session -- took it to 35): adding one means justifying it or demoting another. | exposure, binning, FOV, camera preset and its relay (`EmissionPath.EmissionMagnification`: a Camera config preset sets both), laser powers, light preset, beam profile, objective and its aberrations (`Objective.ZernikePreset`), filter cube, label, quality |
| **Advanced** | Physical parameters a user knows the meaning of and may tune to match their own setup. Read-only readouts. | noise values, NA, refractive indices, labelling density, drift, background, filter wheels, stage speed, GPU switch, disk cache |
| **Expert** | Numerics, caches, debugging, model-shape parameters, overrides of library data, custom dyes. | PSF model and oversampling, BrightField sampling, mean-field limits, nucleus shape, Zernike coefficients, Dye1-3 |
| **Test** | Only what automated checks need (deterministic stacks, hooks). Never shown in MM: created only when the process has `ISC_TEST=1`, whatever `Detail` says; named `Test_*`. Never something a user needs to reproduce a result. | `Test_AcqMode`, `Test_GenerateStack`, `Test_StackLength`, `Renderer.Test_WriteRegistryTo` |

- A readout is Advanced (Expert if it only helps debugging).
- Pre-init only when a change needs a reload (`RandomSeed`, `Detail`; the camera size was pre-init `FovSize` until 2026-11-18).
- Device tiers follow the same rules: the hub's `DetectInstalledDevices` offers the devices at or below `Detail`
  (the filter wheels are Advanced: in Basic the `FilterCube` holds the filters).

## 7. Couplings

- A **combination or preset** (FilterCube, `Lasers.Preset`, `Camera.CameraPreset`, `Objective` positions,
  `Renderer.Quality`, MM config groups) sets its members. Setting a member by hand turns the combination to `Custom`
  (or `None` for a light preset); a position that is a combination of other settings is derived from them, not
  stored.
- Effects across devices go **only** through the hub: a row's setter changes `SceneState`, the coupling calls
  `InSiliScopeHub::Notify(key)` for every setting it changed, and each device refreshes its rows bound to that key.
  No device holds a pointer to another.
- What a change invalidates is the row's `invalidate` (None / Stack / Live / All).

## 8. The engine contract

- Every physical setting is an engine option of `ScopeSpec` (`engine/scope/ScopeMovie`; the viewer), so the cli, the viewer and webSMLM can render the same frame.
  `Registry/SceneSettings.cpp` turns the settings into the spec; `Renderer.WriteScopeSpecTo` writes it to a file.
- MM-only plumbing (shutters, turret positions, Test rows, caches) stays in the adapter.
- Specimens and targets go through the registry (`data/specimens.json`), never through adapter code.

## 9. Checklists

**A new property:** one row in `Registry/PropertyTable.cpp` (device, name without group prefix, tier, binding to a
`SceneState` setting or engine option, limits/choices, invalidate, one-line help); the setting in `SceneState` and in
`BuildScopeSpec` if new; couplings in `Registry/Couplings.cpp`; a check in `tools/test_insiliscope.py` or
`tools/test_cellfield_stage.py`; regenerate the property reference (`tools/gen_property_reference.py` ->
`docs/micro-manager.md`) and, if a config group sets it, the configs (`tools/gen_mm_configs.py`, checked by
`tools/test_mm_configs.py`); docs; a gallery entry if it changes the image (not for caches or preparation switches).

**A new viewer setting** (an engine option the viewer sends, a world parameter `p.*`): a property for it (above), or a
line in `tools/mm_cfg_map.py` `VIEWER_ONLY` saying why Micro-Manager has none -- `tests/web/viewer_mm_cfg.mjs` fails on
a viewer option neither covers. `tools/gen_mm_configs.py` then learns its row for the viewer's .cfg export (the table
`self.ISC_MM_CFG` in `web/live/mm_config.js`); `tools/test_viewer_cfg.py` loads the export in Micro-Manager and
compares the spec. A number with more than 4 significant decimals (a dye's rates) is a text row (`AsTextNumber`):
MMDevice keeps 4 decimals of a float property.

**A new target in a specimen:** the core geometry; its entry in `data/specimens.json` (name, option prefix, core
structure) and its `typicalLabels` per mode (with references); its engine options (`<prefix>-*`);
its label rows (`TargetLabel(device, s)` in the specimen's block of the registry).

**A new specimen:** the core generator and ABI; its entry in `data/specimens.json` (the `SampleHolder` position and
the viewer's choice come from it); when it has settings of its own, a specimen device (section 3: `Devices/Peripherals.*`, `InSiliScopeHub::Peripherals`,
`CreateDevice`, `tools/isc_mm.py` `ALL_DEVICES`) with its rows bound to its engine options; its params in
`ScopeSpecimenParams` (so `BuildSampleSettings` sees them); its targets (above); a check in `tools/test_specimens.py`.

**A new light source:** a Shutter device (section 5), the engine option, a parity case, the configs.

**Naming:** the device is the group, so property names carry no group prefix (`NA`, not `Objective.NA`);
per-target rows are `<Target>_<Name>`; sensor-specific rows are `sCMOS_` / `EMCCD_`; MM's standard keywords
(`Exposure`, `Binning`, `State`, `Label`, `Position`, ...) stay as they are.

## 10. Files

| File | What |
|---|---|
| `InSiliScopeHub.*` | the hub: Detail, RandomSeed, the device list (`Peripherals()`), notifications |
| `Registry/SceneState.*` | every setting (atomics; options and strings under a mutex) |
| `Registry/PropertyTable.*` | the property registry: one row per property |
| `Registry/RegistryDevice.h` | the base of every device: creates its rows for the session's tiers, the generic handler |
| `Registry/Couplings.cpp` | presets, dye loads, camera presets |
| `Registry/SceneSettings.*` | the settings as the engine's spec and structures |
| `Devices/Peripherals.*` | the turrets, wheels, shutters, magnifier and generic devices |
| `InSiliScopeCamera.*`, `SMLMImageGeneration.cpp` | the camera: acquisition, live loop, precomputed stack (Test) |
| `InSiliScopeXYStage.*`, `InSiliScopeZStage.*` | the stages |
| `tools/isc_mm.py` | loading the devices in pymmcore-plus (the test scripts) |
| `config/inSiliScope_{Basic,Advanced,Expert}.cfg` | the shipped configurations (release assets): devices, roles, the Channel / Objective / Aberrations / Camera / Quality / Drift / Specimen / Illumination groups (+ `BfpPosition`, Advanced and up), startup, pixel sizes per objective x camera; written by `tools/gen_mm_configs.py` (never by hand; `--check`), loaded and checked by `tools/test_mm_configs.py` |
| `tools/mm_cfg_map.py`, `web/live/mm_cfg.js` | the viewer's Micro-Manager .cfg export: the option -> property table learnt from the registry (in `gen_mm_configs.py`), and the writer |
| `docs/micro-manager.md` (its "Devices and properties" section) | every device and property with tier, default, values and help; written by `tools/gen_property_reference.py` from the registry (the Test row `Renderer.Test_WriteRegistryTo` exports it) |
