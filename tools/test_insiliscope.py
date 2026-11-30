"""Smoke test for the inSiliScope device adapter (the hub and its devices), using pymmcore-plus.

Exercises: the device layout and the property tiers (Detail Basic / Advanced / Expert; the Test rows only with
ISC_TEST=1), pre-init enforcement (the hub's RandomSeed and Detail; the camera's size is post-init, tools/test_fov.py), background stack generation,
reproducibility (same seed + settings -> identical precomputed stack), pixel shape/dtype, live mode end-to-end,
couplings across devices (a dye pick loading its light preset and filter cube, a camera preset its noise values and
sensor pixel, the pixel size from sensor / objective / emission path), the light sources' shutters (none open: dark
frames), and that changing a noise parameter while live actually changes subsequent frames. Then the photophysics,
EMCCD, illumination/background and GPU checks.

Requires an MM nightly build installed (e.g. via `mmcore install`) whose device-interface version matches the
checked-out mmCoreAndDevices submodule commit; ADAPTER_DIR (e.g. adapter/inSiliScope/build/Release/x64) is searched
first. See docs/dev/BUILD_AND_USAGE.md. Under 5 minutes.
"""

import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from isc_mm import (ALL_DEVICES, brightfield, custom_microtubule_dye, generate_stack, label, load_scope,  # noqa: E402
                    precomputed, search_paths, set_light, timed_prints)

import numpy as np  # noqa: E402
from pymmcore_plus import CMMCorePlus  # noqa: E402

timed_prints()
t_start = time.time()

core = CMMCorePlus()
core.setDeviceAdapterSearchPaths(search_paths())


def fresh(seed=42, frames=5, **kw):
    """A fresh scope (a fresh hub: no illumination history), stacks of `frames` (what the check reads)."""
    core.unloadAllDevices()
    load_scope(core, seed=seed, **kw)
    core.setProperty("Camera", "Test_StackLength", str(frames))


def offset():
    return float(core.getProperty("Camera", "OffsetADU"))


def snaps(n):
    out = []
    for _ in range(n):
        core.snapImage()
        out.append(core.getImage().astype(np.float64))
    return out


# --- device layout, pre-init, tiers ---------------------------------------
fresh()
for label, prop in (("Hub", "RandomSeed"), ("Hub", "Detail")):
    assert core.isPropertyPreInit(label, prop), f"{label}.{prop} should be pre-init"
hub_children = set(core.getInstalledDevices("Hub"))
assert set(ALL_DEVICES) <= hub_children, f"the hub should offer every device (Expert): missing {set(ALL_DEVICES) - hub_children}"
for prop in ("SensorWidthPx", "SensorHeightPx"):   # the sensor's size: set any time but during a sequence (test_fov.py)
    assert not core.isPropertyPreInit("Camera", prop), f"Camera.{prop} should be settable after startup"
    assert core.getPropertyUpperLimit("Camera", prop) == 4096, prop
print("Layout OK: hub + %d devices, pre-init RandomSeed/Detail, Camera.SensorWidthPx/SensorHeightPx" % len(ALL_DEVICES))

STANDARD = {"Name", "Description", "HubID", "State", "Label", "Position", "Exposure", "Binning", "PixelType",
            "CameraName", "CameraID", "TransposeMirrorX", "TransposeMirrorY", "TransposeXY", "TransposeCorrection"}


def own_props(devices):
    return {(d, p) for d in devices for p in core.getDevicePropertyNames(d)
            if p not in STANDARD and not core.isPropertyPreInit(d, p) and not p.startswith("Test_")}


expert = own_props(ALL_DEVICES)
core.unloadAllDevices()
WHEELS = ("ExcitationFilter", "Dichroic", "EmissionFilter")
load_scope(core, detail="Basic", devices=[d for d in ALL_DEVICES if d not in WHEELS])
basic = own_props([d for d in ALL_DEVICES if d not in WHEELS])
assert not set(WHEELS) & set(core.getInstalledDevices("Hub")), "Basic: the hub should not offer the Advanced filter wheels"
assert basic < expert, "Basic should show a subset of Expert"
assert len(basic) <= 40, f"Basic shows {len(basic)} properties (cap 40): {sorted(basic)}"
for must in (("Camera", "CameraPreset"), ("Lasers", "Laser640KWcm2"), ("Lasers", "Preset"), ("Lasers", "BfpPosition"), ("Lasers", "Pattern"),
             ("CellField", "Microtubules_Label"),
             ("CellField", "Microtubules_Mode"), ("CellField", "NuclearPores_Label"), ("CellField", "NuclearPores_Mode"),
             ("EmissionPath", "EmissionMagnification"),
             ("Renderer", "Quality"), ("TransmittedLamp", "IntensityPhotonsPerPxPerSec"), ("TestTarget", "Polarity"), ("TestTarget", "Chrome_Label"), ("TestTarget", "Chrome_Mode")):
    assert must in basic, f"{must} should be Basic"
for hidden in (("Objective", "NA"), ("Renderer", "PsfOversampling"), ("Camera", "GainElectronsPerADU"),
               ("CellField", "NuclearLamina_Label")):   # (a target off by default beside one on: Advanced)
    assert hidden not in basic and hidden in expert, f"{hidden} should be above Basic"
print(f"Tiers OK: Basic shows {len(basic)} properties, Expert {len(expert)}")
fresh()

# --- precomputed stack (Test rows): generate, snap -------------------------
precomputed(core)
generate_stack(core)
print("Stack generation status:", core.getProperty("Camera", "Test_StackGenerationStatus"))
core.snapImage()
img = core.getImage()
assert img.shape == (128, 128), f"expected (128, 128), got {img.shape}"
assert img.dtype == np.uint16, f"expected uint16, got {img.dtype}"
assert img.std() > 0, "expected a non-blank frame"
print("Snap OK. Image shape:", img.shape, "dtype:", img.dtype, "std:", img.std())

# --- reproducibility: same seed + settings -> byte-identical stack ----------
frames_a = [img.astype(np.float64)] + snaps(4)
fresh(seed=42)
precomputed(core)
generate_stack(core)
frames_b = snaps(5)
for i, (a, b) in enumerate(zip(frames_a, frames_b)):
    assert np.array_equal(a, b), f"frame {i} differs between two runs with the same seed"
fresh(seed=43)
precomputed(core)
generate_stack(core)
assert not np.array_equal(snaps(1)[0], frames_a[0]), "a different RandomSeed should give a different frame"
print("Reproducibility OK: same seed -> identical frames, another seed -> another frame")

# --- live mode -------------------------------------------------------------
precomputed(core, False)
core.startSequenceAcquisition(10, 20.0, True)
while core.isSequenceRunning():
    time.sleep(0.02)
time.sleep(0.2)
live_frames = []
while core.getRemainingImageCount() > 0:
    live_frames.append(core.popNextImage())
assert len(live_frames) >= 2, f"expected several live frames, got {len(live_frames)}"
assert not np.array_equal(live_frames[0], live_frames[-1]), "expected live frames to differ over time"
print("Live mode OK:", len(live_frames), "frames captured, frames vary over time")

# --- defaults and couplings across devices ----------------------------------
# The defaults are the data's (data/dyes/library.json, data/specimens.json, data/dyes/light_path.json), not numbers
# pinned here: every target in the library's default mode, labelled with its typical label (a target whose registry
# entry has defaultDye None: unlabelled) at its typical labelling, with its linkage preset and imager; the Lasers' Auto
# preset combines the labelled targets' presets (both lines, the multi-band cube when their filters differ: the
# microtubules' ATTO 655 at 640 nm and the pores' Cy3B at 561 nm); the pores off leave the microtubules' preset.
assert not core.hasProperty("Fluorophores", "Mode"), "no experiment-wide mode since issue 15"
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
LIB = json.load(open(os.path.join(DATA, "dyes", "library.json"), encoding="utf8"))
LIGHT = json.load(open(os.path.join(DATA, "dyes", "light_path.json"), encoding="utf8"))
REG = {t["id"]: t for sp in json.load(open(os.path.join(DATA, "specimens.json"), encoding="utf8"))["specimens"]
       for t in sp.get("targets", [])}
fresh(pores=True)
MODE = LIB["default"]["mode"]
for mm, tid in (("Microtubules", "microtubules"), ("NuclearPores", "npcs"), ("NuclearLamina", "lamin")):
    typical, off = LIB["typicalLabels"][tid][MODE], REG[tid].get("defaultDye") == "None"
    got = {k: core.getProperty("CellField", f"{mm}_{k}") for k in ("Mode", "Label", "Binder", "ImagerNanoMol")}
    want = {"Mode": MODE, "Label": "None" if off else "Typical", "Binder": LIB["linkagePresets"]["defaults"][tid],
            "ImagerNanoMol": REG[tid]["paint"]["imagerNm"]}
    assert all(float(got[k]) == v if k == "ImagerNanoMol" else got[k] == v for k, v in want.items()), \
        f"{mm}: {got}, the data say {want}"
    if not off:
        assert core.getProperty("Fluorophores", f"{mm}_EffectiveDye") == f"{typical['dye']} ({MODE})"
        assert float(core.getProperty("CellField", f"{mm}_LabelingPct")) == typical["labelingPct"]
cube = LIGHT["multiTarget"]["dichroic"] + "+" + LIGHT["multiTarget"]["emissionFilter"]
assert core.getProperty("Lasers", "Preset") == "Auto" and core.getProperty("FilterCube", "Label") == cube and \
    float(core.getProperty("Lasers", "Laser561KWcm2")) > 0 and float(core.getProperty("Lasers", "Laser640KWcm2")) > 0, \
    "two labelled targets: Auto, both lines on, the multi-band cube"
assert "None" in core.getAllowedPropertyValues("CellField", "NuclearPores_Label")
assert float(core.getProperty("Fluorophores", "NuclearPores_PhotonsPerSecOn")) > 0
core.setProperty("CellField", "NuclearPores_Label", "None")
alone = LIGHT["defaults"]   # the default light path = the microtubules' typical label's preset
assert core.getProperty("Lasers", "Preset") == "Auto" and \
    core.getProperty("FilterCube", "Label") == alone["dichroic"] + "+" + alone["emissionFilter"] and \
    float(core.getProperty("Lasers", "Laser561KWcm2")) == 0, f"the pores off: the microtubules' {alone['preset']} light"
core.setProperty("CellField", "NuclearPores_Label", "Typical")
core.setProperty("CellField", "NuclearPores_Mode", "dSTORM")
assert core.getProperty("Fluorophores", "NuclearPores_EffectiveDye") == "AF647 (dSTORM)"
assert float(core.getProperty("CellField", "NuclearPores_LabelingPct")) == LIB["typicalLabels"]["npcs"]["dSTORM"]["labelingPct"], \
    "the pores' mode change sets their typical labelling"
assert core.getProperty("Fluorophores", "Microtubules_EffectiveDye") == "ATTO655 (DNA-PAINT)", "the other target keeps its mode"
print("Defaults OK (the data's): typical labels, linkage, imager per target, the lamina off; Auto light 561 + 640 nm "
      "(multi-band cube); pores None -> the microtubules' preset; pores dSTORM -> their typical dSTORM label")
fresh()
# The pixel: the sensor pixel / (objective x emission path magnification).
def pixel_nm():
    mag = float(core.getProperty("Objective", "Label").split("x/")[0]) * float(core.getProperty("EmissionPath", "EmissionMagnification"))
    return 1000 * float(core.getProperty("Camera", "SensorPixelUm")) / mag


assert abs(float(core.getProperty("Camera", "PixelSizeNm")) - pixel_nm()) < 1e-3, core.getProperty("Camera", "PixelSizeNm")
assert abs(core.getPixelSizeUm() - pixel_nm() / 1000) < 1e-6 or core.getPixelSizeUm() == 0, core.getPixelSizeUm()
# The label list follows the mode: Typical plus the dyes with data in it (and the custom dyes, Expert).
DSTORM_DYES = {"AF647", "AF532", "Cy5", "ATTO655", "Cy3B", "Custom"}
PALM_DYES = {"mEos3.2", "Dendra2", "PAmCherry2", "Custom"}
PAINT_DYES = {"ATTO655", "ATTO542", "Cy3B", "Custom"}
CUSTOM = {"Dye1", "Dye2", "Dye3"}
assert set(core.getAllowedPropertyValues("CellField", "Microtubules_Label")) == {"Typical"} | PAINT_DYES | CUSTOM | {"None"}
core.setProperty("CellField", "Microtubules_Mode", "PALM")
assert set(core.getAllowedPropertyValues("CellField", "Microtubules_Label")) == {"Typical"} | PALM_DYES | CUSTOM | {"None"}, \
    core.getAllowedPropertyValues("CellField", "Microtubules_Label")
assert core.getProperty("Fluorophores", "Microtubules_EffectiveDye") == "mEos3.2 (PALM)"
core.setProperty("CellField", "Microtubules_Label", "Dendra2")
core.setProperty("CellField", "Microtubules_Mode", "dSTORM")
assert set(core.getAllowedPropertyValues("CellField", "Microtubules_Label")) == {"Typical"} | DSTORM_DYES | CUSTOM | {"None"}
assert core.getProperty("CellField", "Microtubules_Label") == "Typical", "a label the new mode lacks becomes Typical"
assert core.getProperty("Fluorophores", "Microtubules_EffectiveDye") == "AF647 (dSTORM)"
# A dye pick (or mode) loads the Auto light preset (here the microtubules' alone: dSTORM-640's lasers and filter cube,
# on their own devices).
core.setProperty("CellField", "Microtubules_Label", "AF647")
assert core.getProperty("Lasers", "Preset") == "Auto", core.getProperty("Lasers", "Preset")
assert core.getProperty("FilterCube", "Label") == "LP650+ChromaET700-75m", core.getProperty("FilterCube", "Label")
assert float(core.getProperty("CellField", "Microtubules_LabelingPct")) == LIB["typicalLabels"]["microtubules"]["dSTORM"]["labelingPct"], \
    "a mode change sets its typical labelling"
core.setProperty("Dichroic", "Label", "Quad")
assert core.getProperty("FilterCube", "Label") == "Custom", "a wheel set by hand makes the cube Custom"
assert core.getProperty("Lasers", "Preset") == "None", "a filter set by hand clears the light preset"
core.setProperty("FilterCube", "Label", "LP570+BP617-73")
assert core.getProperty("Dichroic", "Label") == "LP570" and core.getProperty("EmissionFilter", "Label") == "BP617-73"
assert core.getProperty("ExcitationFilter", "Label") == "None", "the presets' cubes have no clean-up filter"
assert "None" in core.getAllowedPropertyValues("EmissionFilter", "Label")
# A laser clean-up filter scales each line by its transmission: a 640 clean-up blocks the 561 line, a 561 one passes it.
core.setProperty("Lasers", "Laser561KWcm2", "1")
on561 = float(core.getProperty("Fluorophores", "Microtubules_PhotonsPerSecOn"))   # AF647 under 640 + 561 nm
core.setProperty("Lasers", "Laser640KWcm2", "0")
only561 = float(core.getProperty("Fluorophores", "Microtubules_PhotonsPerSecOn"))
assert only561 > 0, only561
core.setProperty("ExcitationFilter", "Label", "BP640-10")
assert core.getProperty("FilterCube", "Label") == "Custom"
assert float(core.getProperty("Fluorophores", "Microtubules_PhotonsPerSecOn")) == 0, "BP640-10 should block 561 nm"
core.setProperty("ExcitationFilter", "Label", "ChromaZET561-10x")
t = float(core.getProperty("Fluorophores", "Microtubules_PhotonsPerSecOn")) / only561
assert 0.9 < t < 1, f"ZET561/10x passes {t:.3f} of the 561 line (FPbase curve: 0.97)"
core.setProperty("ExcitationFilter", "Label", "None")
assert float(core.getProperty("Fluorophores", "Microtubules_PhotonsPerSecOn")) == only561
core.setProperty("Lasers", "Laser561KWcm2", "0")
assert on561 == only561, "LP570 transmits 640 nm: that line never reaches the sample"
# A camera preset: noise values, sensor pixel (the pixel size follows), sensor type.
core.setProperty("Camera", "CameraPreset", "iXonUltra897")
assert core.getProperty("Camera", "CameraType") == "EMCCD" and float(core.getProperty("Camera", "SensorPixelUm")) == 16
assert abs(float(core.getProperty("Camera", "PixelSizeNm")) - pixel_nm()) < 1e-3, core.getProperty("Camera", "PixelSizeNm")
core.setProperty("EmissionPath", "EmissionMagnification", "1.6")
core.setProperty("Objective", "Label", "60x/1.20 Water")
assert float(core.getProperty("Objective", "NA")) == 1.2 and abs(float(core.getProperty("Camera", "PixelSizeNm")) - pixel_nm()) < 1e-3
core.setProperty("Objective", "NA", "1.1")
assert core.getProperty("Objective", "Label") == "Custom", "an NA set by hand makes the turret position Custom"
realistic = core.getProperty("Renderer", "PsfOversampling")
core.setProperty("Renderer", "PsfOversampling", str(int(realistic) - 2))
assert core.getProperty("Renderer", "Quality") == "Custom"
core.setProperty("Renderer", "Quality", "Realistic")
assert core.getProperty("Renderer", "PsfOversampling") == realistic
print("Defaults and couplings OK: dye -> light preset + cube, wheels <-> cube, camera preset -> sensor pixel, "
      "objective/emission path -> pixel size, quality <-> numerics")

# --- the light: no shutter open gives dark frames ----------------------------
fresh()
precomputed(core)
set_light(core, False, False)
generate_stack(core)
dark = np.stack(snaps(5))
assert abs(dark.mean() - offset()) < 1.0, f"no light: dark frames around the offset {offset()}, got mean {dark.mean():.2f}"
set_light(core, True, False)
generate_stack(core)
lit = np.stack(snaps(5))
assert lit.mean() > dark.mean() + 1.0, "the lasers' shutter open should light the sample"
# Both open: the fluorescence plus the lamp through one camera (the lamp dimmed so the fluorescence shows).
core.setProperty("TransmittedLamp", "IntensityPhotonsPerPxPerSec", "4000")
set_light(core, False, True)
generate_stack(core)
lamp = np.stack(snaps(5))
set_light(core, True, True)
generate_stack(core)
both = np.stack(snaps(5))
fl, added = lit.mean() - dark.mean(), both.mean() - lamp.mean()
assert abs(added - fl) < 0.1 * fl, f"both lights: {added:.1f} ADU above the lamp alone, the lasers alone give {fl:.1f}"
# Live: the same sum (each frame its own time, so only roughly).
precomputed(core, False)
live = {}
for name, epi, trans in (("lamp", False, True), ("both", True, True)):
    set_light(core, epi, trans)
    live[name] = np.stack(snaps(3)).mean()
assert live["both"] - live["lamp"] > 0.3 * fl, live
precomputed(core)
print(f"Shutters OK: dark {dark.mean():.2f} ADU with no light, {lit.mean():.2f} ADU with the lasers open, "
      f"both = lamp + {added:.1f} ADU (lasers alone {fl:.1f}); live both - lamp {live['both'] - live['lamp']:.1f} ADU")

# --- labelling: fewer labelled sites, less light -----------------------------
# dSTORM AF647 (no imager background); the initial ON burst switched off in a custom dye (InitialOnSec 0). Each
# stack on a fresh scope: a stack continues the illumination history of its spot.
FAST = [("Renderer", "PsfModel", "Gaussian"), ("SampleHolder", "BackgroundPhotonsPerSec", "0")]


def stack_frames(settings, n=20, seed=42, skip=0, dye_edits=None):
    """Fresh scope, apply settings ((device, prop, value) list) and dye edits, return n stack frames after skip."""
    fresh(seed=seed, frames=skip + n)
    precomputed(core)
    for dev, p, v in settings:
        core.setProperty(dev, p, v)
    if dye_edits:
        custom_microtubule_dye(core, **dye_edits)
    generate_stack(core)
    snaps(skip)
    return np.stack(snaps(n))


def mean_signal(pct):
    fr = stack_frames(FAST + [("CellField", "Microtubules_Mode", "dSTORM"), ("CellField", "Microtubules_Label", "AF647"),
                              ("CellField", "Microtubules_LabelingPct", str(pct))], n=50,
                      dye_edits={"InitialOnSec": 0})
    return fr.mean() - offset()


sig_full, sig_low = mean_signal(70), mean_signal(7)
assert sig_low < 0.3 * sig_full, f"expected 7% labelling to give ~1/10 of the 70% signal ({sig_low:.3f} vs {sig_full:.3f})"
print(f"Labelling OK: mean signal {sig_full:.3f} -> {sig_low:.3f} ADU from 70% to 7% labelled sites")

# --- live: a noise parameter changes subsequent frames (the live pace: tools/bench_live.py) ---
fresh()
core.setProperty("Renderer", "PsfModel", "Gaussian")
core.setProperty("Camera", "Exposure", "20")
core.setProperty("Camera", "OffsetStdADU", "0.0")
core.setProperty("SampleHolder", "BackgroundPhotonsPerSec", "0.0")
core.setProperty("CellField", "Microtubules_LabelingPct", "0")   # noise only: no dyes, no imager background
core.setProperty("CellField", "Microtubules_ImagerNanoMol", "0")
std_before = float(np.std(snaps(1)[0]))   # (a snap takes a frame started after the call)
core.setProperty("Camera", "OffsetStdADU", "50.0")
std_after = float(np.std(snaps(1)[0]))
assert std_after > std_before + 10.0, f"OffsetStdADU=50 live should raise the pixel std ({std_before:.3f} -> {std_after:.3f})"
print(f"Live settings OK: OffsetStdADU change took effect live (std {std_before:.2f} -> {std_after:.2f})")

# --- PsfInterp and Zernike presets -------------------------------------------
fresh()
precomputed(core)
for dev, p, v in (("Objective", "ZernikePreset", "AstigmatismModerate"), ("Objective", "PsfZRangeUm", "2"),
                  ("Objective", "PsfZStepUm", "0.2"), ("CellField", "Microtubules_LabelingPct", "0.02")):
    core.setProperty(dev, p, v)   # sparse labelling: Fft placement is one Fourier shift per emitter
INTERP_VALUES = {"Nearest", "Linear", "Cubic", "Fft"}
assert set(core.getAllowedPropertyValues("Renderer", "PsfInterp")) == INTERP_VALUES
for interp in sorted(INTERP_VALUES):
    core.setProperty("Renderer", "PsfInterp", interp)
    generate_stack(core)
    assert snaps(1)[0].std() > 0, f"expected a non-blank frame at PsfInterp={interp}"
assert {"SaddlePoint", "ExtendedRange", "ExtendedRangeStrong"} <= set(core.getAllowedPropertyValues("Objective", "ZernikePreset"))
core.setProperty("Objective", "ZernikePreset", "ExtendedRangeStrong")
coeffs = core.getProperty("Objective", "ZernikeCoefficients").split()
assert len(coeffs) == 28 and float(coeffs[25]) == 0.3, f"expected 28 coefficients with j=25 = 0.3, got {coeffs}"
core.setProperty("Objective", "ZernikeCoefficients", "0 0 0 0 0 0.15 0 0 0 0 0 0 0 0 0")
zc = core.getProperty("Objective", "ZernikeCoefficients").split()
assert len(zc) == 28 and float(zc[5]) == 0.15, f"a 15-value Zernike list should be accepted, got {zc}"
assert not core.hasProperty("Objective", "PsfMaskType") and not core.hasProperty("Renderer", "PsfMaskType"), \
    "the DoubleHelix mask is not in Micro-Manager"
print(f"PSF OK: {len(INTERP_VALUES)} placement modes render, Zernike presets / 28 coefficients / 15-value lists")

# --- label modes, dye edits ----------------------------------------------------
MODES = {"dSTORM": "AF647", "PALM": "mEos3.2", "DNA-PAINT": "ATTO655", "WideField": "mEGFP"}
GAUSS = [("Renderer", "PsfModel", "Gaussian")]
mode_sig = {}
for mode, extra in MODES.items():
    fr = stack_frames(GAUSS + [("CellField", "Microtubules_Mode", mode), ("CellField", "Microtubules_Label", extra)], n=20,
                      dye_edits={"InitialOnSec": 0} if mode == "dSTORM" else None)
    assert fr.std() > 0, f"expected a non-blank {mode} movie"
    mode_sig[mode] = fr.mean() - offset()
assert mode_sig["WideField"] > 10 * mode_sig["dSTORM"], f"the mean field should be far brighter than blinks: {mode_sig}"
DSTORM = GAUSS + [("CellField", "Microtubules_Mode", "dSTORM"), ("CellField", "Microtubules_Label", "AF647")]
lib = stack_frames(DSTORM, n=100, dye_edits={"InitialOnSec": 0})
dim = stack_frames(DSTORM, n=100, dye_edits={"InitialOnSec": 0, "Qy": 0.05})
assert dim.mean() - offset() < 0.5 * (lib.mean() - offset()), "a lower quantum yield should give less light"
print("Label modes OK: " + ", ".join(f"{m} {v:.2f}" for m, v in mode_sig.items()) + " ADU above offset; custom dye edit applies")

# --- EMCCD: excess noise doubles the variance; bit-depth clip --------------------
NO_DYES = [("CellField", "Microtubules_LabelingPct", "0"), ("CellField", "Microtubules_ImagerNanoMol", "0")]
bg_only = GAUSS + NO_DYES + [("SampleHolder", "BackgroundPhotonsPerSec", "2000"), ("Camera", "ReadNoiseElectrons", "0"),
                             ("Camera", "OffsetStdADU", "0"), ("Camera", "sCMOS_GainStdPctPerPixel", "0"),
                             ("Camera", "GainElectronsPerADU", "1"), ("Camera", "DarkCurrentElectronsPerSec", "0")]
sc = stack_frames(bg_only, n=10)
em = stack_frames(bg_only + [("Camera", "CameraType", "EMCCD"), ("Camera", "EMCCD_CicElectrons", "0")], n=10)
fano_sc = sc.var(axis=0).mean() / (sc.mean() - offset())
fano_em = em.var(axis=0).mean() / (em.mean() - offset())
assert 0.8 < fano_sc < 1.2 and 1.7 < fano_em < 2.3, f"variance/mean sCMOS {fano_sc:.2f}, EMCCD {fano_em:.2f}"
em8 = stack_frames(bg_only + [("Camera", "CameraType", "EMCCD"), ("Camera", "BitDepth", "8")], n=2)
assert em8.max() <= 255, f"EMCCD BitDepth=8 must clip at 255, got {em8.max()}"
# The per-pixel gain / read-noise spreads are the sCMOS's: an EMCCD's frames do not change with them.
EMCCD = bg_only + [("Camera", "CameraType", "EMCCD")]
spread = [("Camera", "sCMOS_GainStdPctPerPixel", "30"), ("Camera", "sCMOS_ReadNoiseStdPctPerPixel", "80")]
assert np.array_equal(stack_frames(EMCCD, n=2), stack_frames(EMCCD + spread, n=2)), "EMCCD must ignore the sCMOS spreads"
plain, spread_on = stack_frames(bg_only, n=2), stack_frames(bg_only + spread, n=2)
assert not np.array_equal(plain, spread_on), "sCMOS spreads should apply"
print(f"EMCCD OK: variance/mean sCMOS {fano_sc:.2f}, EMCCD {fano_em:.2f}; 8-bit clip holds; the sCMOS spreads apply to "
      "sCMOS only")

# --- illumination profile, geometry (epi / HILO / TIRF) and background fade --------------------------
flat_bg = GAUSS + NO_DYES + [("SampleHolder", "BackgroundPhotonsPerSec", "400")]
illum = stack_frames(flat_bg + [("Lasers", "IlluminationProfile", "Gaussian"), ("Lasers", "BfpPosition", "0")],
                     n=5).mean(axis=0) - offset()
assert illum[:10, :10].mean() < 0.5 * illum[54:74, 54:74].mean(), "Gaussian illumination must dim the corners"
decay = stack_frames(flat_bg + [("SampleHolder", "BackgroundDecaySec", "0.5")], n=40)
assert decay[-1].mean() < decay[0].mean(), "background fade must lower the background over time"
# The regime and depth readouts follow the BFP position (the 1.40 objective's pupil edge: 1.40 / 1.337 = 1.047).
fresh()
for bfp, regime in (("0", "Epi"), ("0.95", "HILO"), ("1.03", "TIRF"), ("1.1", "Clipped")):
    core.setProperty("Lasers", "BfpPosition", bfp)
    assert core.getProperty("Lasers", "IlluminationRegime") == regime, f"BfpPosition {bfp} should be {regime}"
    depth = float(core.getProperty("Lasers", "IlluminationDepthNm"))
    if regime == "TIRF":
        assert 120 < depth < 200, f"TIRF at 1.03 and 640 nm: d ~ 155 nm, got {depth:.0f}"
    if regime == "Epi":
        assert depth == -1, f"epi has no depth, got {depth}"
# A mode or dye pick applies the Auto preset's lasers and filters, not its geometry (2026-11-05)
core.setProperty("Lasers", "BfpPosition", "0.4")
mt_mode = core.getProperty("CellField", "Microtubules_Mode")
core.setProperty("CellField", "Microtubules_Mode", "dSTORM")
assert core.getProperty("Lasers", "Preset") == "Auto", "a mode pick applies the Auto preset"
assert float(core.getProperty("Lasers", "BfpPosition")) == 0.4, "a mode pick leaves BfpPosition"
core.setProperty("CellField", "Microtubules_Mode", mt_mode)
assert float(core.getProperty("Lasers", "BfpPosition")) == 0.4, "a mode pick leaves BfpPosition"
core.setProperty("Lasers", "Preset", "dSTORM-640")
assert float(core.getProperty("Lasers", "BfpPosition")) == 0, "a preset without a geometry sets epi"
core.setProperty("Lasers", "Preset", "Auto")
assert float(core.getProperty("Lasers", "BfpPosition")) == 0.95, "the DNA-PAINT Auto preset sets HILO"
# A clipped spot lights no dye and no imager (the autofluorescence background stays); TIRF cuts the imager background.
clipped = stack_frames(GAUSS + [("Lasers", "BfpPosition", "1.1")], n=3)
no_dyes = stack_frames(GAUSS + NO_DYES + [("Lasers", "BfpPosition", "1.1")], n=3)
assert np.array_equal(clipped, no_dyes), "a clipped spot (beyond the pupil edge) must light nothing"
# (Labelling 0 % is no label, and no imager: a trace of sites instead.)
PAINT_BG = GAUSS + [("CellField", "Microtubules_LabelingPct", "0.001"), ("CellField", "Microtubules_ImagerNanoMol", "5")]
bg_epi = stack_frames(PAINT_BG + [("Lasers", "BfpPosition", "0")], n=3).mean() - offset()
bg_tirf = stack_frames(PAINT_BG + [("Lasers", "BfpPosition", "1.03")], n=3).mean() - offset()
assert bg_tirf < 0.1 * bg_epi, f"TIRF should cut the free-imager background (epi {bg_epi:.1f}, TIRF {bg_tirf:.1f} ADU)"
print(f"Background OK: illumination dims corners, fade decays; regimes Epi/HILO/TIRF/Clipped read back, clipped is "
      f"dark, the imager background epi {bg_epi:.1f} -> TIRF {bg_tirf:.1f} ADU")

# --- GPU vs CPU: the same frames up to float32 rounding (skipped without a usable GPU) ---
KERNEL = [("Objective", "PsfKernelHalfWidthNm", "3000")]
gpu_frames = stack_frames(KERNEL + [("Renderer", "UseGpu", "On")], n=10)
status = core.getProperty("Renderer", "GpuStatus")
if status.startswith("GPU"):
    cpu_frames = stack_frames(KERNEL + [("Renderer", "UseGpu", "Off")], n=10)
    same = (gpu_frames == cpu_frames).mean()
    assert same > 0.999, f"GPU/CPU frames agree on only {100*same:.4f}% of pixels"
    # PALM: two groups (pre, main) and a continuous population (the pre state,
    # CPU) added to the GPU's blinks before its noise.
    PALM = KERNEL + [("CellField", "Microtubules_Mode", "PALM")]
    gpu_palm = stack_frames(PALM + [("Renderer", "UseGpu", "On")], n=10)
    assert core.getProperty("Renderer", "GpuStatus").startswith("GPU"), core.getProperty("Renderer", "GpuStatus")
    same_palm = (gpu_palm == stack_frames(PALM + [("Renderer", "UseGpu", "Off")], n=10)).mean()
    assert same_palm > 0.998, f"PALM GPU/CPU frames agree on only {100*same_palm:.4f}% of pixels"
    # Two blinking labels (issue 15): the pores' Cy3B (561 nm kernel) with the microtubules' ATTO 655, two kernels on
    # the GPU; both ATTO 655: two groups on one kernel's planes (held once). (Not dSTORM from a fresh clock: every dye
    # starts ON, ~43000 ADU, where the GPU's float32 Poisson draw takes another branch than the CPU's on ~1/3 of the
    # pixels, with or without the pores.)
    for name, extra in (("pores Cy3B", []), ("pores ATTO 655", [("CellField", "NuclearPores_Label", "ATTO655")])):
        TWO = KERNEL + [("CellField", "NuclearPores_Label", "Typical")] + extra
        gpu_two = stack_frames(TWO + [("Renderer", "UseGpu", "On")], n=10)
        st2 = core.getProperty("Renderer", "GpuStatus")
        assert st2.startswith("GPU"), f"{name}: {st2}"
        same_two = (gpu_two == stack_frames(TWO + [("Renderer", "UseGpu", "Off")], n=10)).mean()
        assert same_two > 0.999, f"{name}: GPU/CPU frames agree on only {100*same_two:.4f}% of pixels"
        print(f"GPU two labels OK ({name}): {100*same_two:.4f}% of pixels identical to the CPU path", flush=True)
    print(f"GPU OK ({status}): {100*same:.4f}% of pixels identical to the CPU path (PALM, with its population: "
          f"{100*same_palm:.4f}%)")
    # The blink render regimes (DNA-PAINT 10 nM, forced by the Renderer rows; 20-frame stacks): binned and mean-field
    # frames come from the CPU with the populations, the GPU splats none of their blinks (no double counting), and
    # each regime's mean signal is the splat's. Mean-field scenes convolve on the D3D11 host (fp16 spectra), so there
    # GPU and CPU agree in the mean, not pixel for pixel.
    def regime_frames(rows, n=3):
        fresh(frames=n)
        precomputed(core)
        for dev, p, v in KERNEL + [("CellField", "Microtubules_ImagerNanoMol", "10")] + rows:
            core.setProperty(dev, p, v)
        generate_stack(core)
        return np.stack(snaps(n))

    regimes = {}
    for name, row in (("splat", ("BlinkBinnedDensityPerUm2", "1e9")), ("binned", ("BlinkBinnedMaxEmitters", "0")),
                      ("mean-field", ("BlinkMeanFieldMaxEmitters", "0"))):
        g, c = (regime_frames([("Renderer",) + row, ("Renderer", "UseGpu", u)]) for u in ("On", "Off"))
        same_r = (g == c).mean()
        if name == "mean-field":
            assert abs(g.mean() - c.mean()) < 0.002 * c.mean(), f"{name}: GPU mean {g.mean():.3f} vs CPU {c.mean():.3f}"
        else:
            assert same_r > 0.998, f"{name}: GPU/CPU frames agree on only {100*same_r:.4f}% of pixels"
        regimes[name] = c
    sig = {k: v.mean() - offset() for k, v in regimes.items()}
    assert (regimes["binned"] != regimes["splat"]).mean() > 0.1, "binned frames should differ from the splat's"
    for k in ("binned", "mean-field"):
        assert abs(sig[k] - sig["splat"]) < 0.02 * sig["splat"], f"{k}: mean signal {sig[k]:.3f} vs the splat's {sig['splat']:.3f}"
    std_splat, std_mf = (regimes[k].std(axis=0).mean() for k in ("splat", "mean-field"))
    assert std_mf < std_splat, f"mean-field frames should fluctuate less than the blinking ({std_mf:.1f} vs {std_splat:.1f})"
    print("Blink regimes OK: GPU = CPU (mean-field in the mean), mean signal splat / binned / mean-field "
          f"{sig['splat']:.1f} / {sig['binned']:.1f} / {sig['mean-field']:.1f} ADU, frame std {std_splat:.0f} -> {std_mf:.0f}")
else:
    print(f"SKIP  GPU vs CPU: no usable GPU ({status})")

core.unloadAllDevices()
print(f"All inSiliScope adapter checks passed ({time.time() - t_start:.0f} s).")
