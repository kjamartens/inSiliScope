///////////////////////////////////////////////////////////////////////////////
// FILE:          ScopeMovie.cpp
// PROJECT:       insiliscope
// SUBSYSTEM:     Simulation engine (no MMDevice dependency)
//-----------------------------------------------------------------------------
// DESCRIPTION:   See ScopeMovie.h (issue 16).
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#include "scope/ScopeMovie.h"
#include "detector/CameraPresets.h"
#include "imaging/BeadMovie.h"
#include "outputs/GroundTruth.h"
#include "imaging/SlideImage.h"
#include "photophysics/LightPast.h"
#include "scope/ScopeResolved.h"

#include "base/CacheDir.h"

#include "imaging/BinnedBlinks.h"
#include "photophysics/BlinkExpectation.h"
#include "scope/BrightfieldRender.h"
#include "photons/LabelPhysics.h"
#include "lightfield/Excitation.h"
#include "lightfield/Illumination.h"
#include "lightfield/LightRecords.h"
#include "photons/ClockMapView.h"
#include "lightfield/LightPath.h"
#include "scope/MemoryBudget.h"
#include "base/MemoryReport.h"
#include "base/Parallel.h"
#include "catalog/Spectra.h"
#include "base/Timing.h"

#include "sample/Sample.h"
#include "lightfield/ScanSpot.h"
#include "lightfield/BfpField.h"
#include "motion/Drift.h"
#include "imaging/PsfKernelCache.h"
#include "imaging/KernelSplat.h"
#include "imaging/ZernikeModes.h"
#include "detector/Camera.h"
#include "imaging/EmitterSplat.h"
#include "gpu/SplatGpu.h"
#include "imaging/PlaneConvolution.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <deque>
#include <cstring>
#include <limits>
#include <condition_variable>
#include <list>
#include <memory>
#include <map>
#include <mutex>
#include <set>
#include <tuple>
#include <complex>
#include <random>
#include <stdexcept>
#if !defined(__EMSCRIPTEN__)
#include <thread>
#endif

#include "insiliscope/diagnostics.h"   // (QueryTimesOut, WorldMemoryOut: diagnostics, not the ABI)

namespace sim {

namespace {

// The default 640 nm intensity, the DNA-PAINT presets' 1 kW/cm^2 (estimate; was
// 0.1607 until 2026-10-05, what gave ATTO 655 the single-dye default's 6375
// photoelectrons/s while ON; scope_movie.js DEFAULT_LASER_640_KW, issue 16).
constexpr double kDefaultLaser640KW = 1.0;

// The structures' option prefixes: the targets of data/specimens.json (JS world.js STRUCTURES), index = ISC_STRUCT_*.
const char* StructurePrefix(int s)
{
   return TargetAt(s).prefix;
}

// The texts of a target's label options (JS scope_movie.js TARGET_TEXT; a new target adds its entry).
struct TargetText
{
   const char* id;
   const char* dev;
   const char* row;
   const char* what;
   const char* sites;
   const char* axis;
};
const TargetText kTargetText[] = {
   { "microtubules", "CellField", "Microtubules", "the microtubules'",
     "% of the binding sites (13 x 8 nm lattice, 1625 /um) that carry a label", "the microtubule axis" },
   { "npcs", "CellField", "NuclearPores", "the nuclear pores'", "% of the 64 Nup96 sites per pore that carry a label",
     "the pore axis" },
   { "lamin", "CellField", "NuclearLamina", "the nuclear lamina's", "% of the lamina points that carry a label",
     "the envelope normal" },
   { "docking", "Nanorulers", "Docking", "the docking strands'",
     "% of the designed docking strands incorporated (each strand on its own: the incorporation efficiency)",
     "the rod axis" },
   { "chrome", "TestTarget", "Chrome", "the chrome's",
     "% of the chrome's single-molecule sites (tt-site-spacing-nm apart) that carry a label", "the chrome's surface" },
};
const TargetText& TextOf(const TargetData& t)
{
   for (const TargetText& x : kTargetText)
      if (!std::strcmp(x.id, t.id))
         return x;
   throw std::runtime_error(std::string("ScopeMovie.cpp: no option texts for target '") + t.id + "' (kTargetText)");
}

// The DNA-origami defaults (core params origami*; JS origami.js ORIGAMI_DEFAULTS).
constexpr double kOrigamiDensity = 1.2, kOrigamiMinSpacingNm = 0, kOrigamiLpNm = 1500, kOrigamiStrandsPerSpot = 5,
                 kOrigamiAttachNm = 7, kOrigamiLinkerNm = 3;

// The design ids (data/origami/designs.json), from the core.
std::vector<std::string> OrigamiDesignIds()
{
   std::vector<std::string> ids;
   for (int32_t i = 0; i < isc_origami_design_count(); ++i)
      ids.push_back(isc_origami_design_id(i));
   return ids;
}

// The part of a settings file a named option belongs to (ScopeOptionPart; docs/dev/SAVE_SETTINGS.md has the table).
// By name, so a new option without a rule here stops Options() at its first use.
const char* PartOf(const std::string& n)
{
   auto starts = [&](const char* p) { return n.compare(0, std::strlen(p), p) == 0; };
   auto in = [&](std::initializer_list<const char*> list) {
      for (const char* k : list)
         if (n == k)
            return true;
      return false;
   };
   if (in({ "disk-cache", "prepare", "illum-geometry", "fresh-basis", "window-y0", "window-rows" }))
      return "host";
   if (in({ "x", "y", "z", "focus-um", "frames", "exposure-ms", "start-sec", "frame0" }) || starts("drift-"))
      return "measurement";
   for (int s = 0; s < TargetCount(); ++s)
      if (starts((std::string(TargetAt(s).prefix) + "-").c_str()))
         return "sample";
   // the hardware: objective and its PSF, camera, beam shape, the parts given by their numbers (a custom line or filter)
   if (in({ "na", "immersion-index", "pixel-nm", "psf-model", "psf-zernike-preset", "psf-mask", "psf-mask-modes",
            "psf-mask-waist", "psf-working-distance-um", "camera-preset", "qe-curve", "qe", "camera-type", "dark-per-sec",
            "gain", "offset", "offset-std", "read-noise", "gain-std-pct", "read-noise-std-pct", "cic", "bit-depth",
            "illum-profile", "illum-fwhm", "laser-custom-nm", "ex-lo-nm", "ex-hi-nm", "dichroic-edge-nm", "em-lo-nm",
            "em-hi-nm", "bf-condenser-na", "bf-wavelength-nm", "bf-aberrations", "fid-blocking-od", "sim-centre-amp",
            "sim-phase-drift-turns-per-sqrt-sec", "sim-phase-drift-turns-per-sec", "sim-anchor", "tube-length-mm",
            "magnification" }))
      return "instrument";
   if (n == "fid-psf-z-range-um" || n == "fid-far-defocus" || n == "fid-clumps-as-one")   // the beads' drawing, as psf-z-range-um
      return "settings";
   // the sample: the specimen and its world, labels and dyes, beads, the medium and the chamber
   if (in({ "seed", "world-seed", "specimen", "mode", "chunk-um", "occupancy", "cell-diam-min-um", "cell-diam-max-um",
            "packing", "chamber-height-um", "background-per-sec", "bf-absorption-per-um", "psf-sample-index",
            "psf-sample-depth-nm", "dye1.source", "dye2.source", "dye3.source" }) ||
       starts("origami-") || starts("fid-") || starts("slide-") || starts("bf-n-") || (starts("dye") && n.find('.') != std::string::npos) ||
       (n.size() > 8 && n.compare(n.size() - 8, 8, "-density") == 0))
      return "sample";
   // how the instrument is driven: the light, the filters in place, the camera's settings, the render quality
   if (starts("laser-") || starts("wf-") || starts("mean-field-") || starts("blink-") || starts("bf-") ||
       starts("sim-") || starts("bfp-") || starts("sheet-") || starts("cslm-") || (starts("psf-") && !starts("psf-sample-")) ||
       in({ "light-preset", "ex-filter", "dichroic", "em-filter", "illum-bfp", "modality", "light-epi", "light-trans",
            "size", "height", "em-gain", "z-range-um" }))
      return "settings";
   return nullptr;
}

struct OptionTable
{
   std::vector<ScopeOption> opts;
   std::deque<std::string> strings;   // storage of the generated names and help texts (a deque: push_back moves no element, so the c_str() handed out stay valid)
};

const OptionTable& Options()
{
   static const OptionTable t = [] {
      OptionTable o;
      auto keep = [&](const std::string& s) {
         o.strings.push_back(s);
         return o.strings.back().c_str();
      };
      auto idx = [](const std::vector<std::string>& list, const char* id) { return static_cast<double>(IndexOf(list, id)); };
      std::vector<ScopeOption>& v = o.opts;
      v = {
         { "seed", 42, "Hub.RandomSeed (cell field = seed ^ 0x43454C4C unless world-seed >= 0; noise as the adapter)" },
         { "world-seed", -1, "cell-field world seed used as is (the viewer's seed); -1 = derive it from seed" },
         { "disk-cache", 1, "per-user cache on disk ($ISC_CACHE_DIR, else %LOCALAPPDATA%/inSiliScope/cache or ~/.cache/insiliscope): 0 = none, 1 = the packed cell positions (a few MB: a rerun with the same seed and cell parameters packs nothing), 2 = also the PSF kernel (one file, up to ~200 MB)" },
         { "prepare", 0, "1 = build the world and the PSF kernel only (warms the caches), no frames" },
         { "window-y0", 0, "a window of the sensor (window-rows > 0): its first row. The movie renders rows window-y0 .. window-y0 + window-rows - 1 of the size x height sensor as a camera of its own, everything defined over the field (beam, background, beads, regime switches, camera maps) the sensor's: a movie rendered in strips (docs/dev/LARGE_RECORDS.md). Not a user setting" },
         { "window-rows", 0, "a window of the sensor: its rows (0 = the whole sensor). With a window the sensor may be up to 16384 px a side. Not a user setting" },
         { "fresh-basis", 0, "1 = a movie's mean-field bleach basis is made for it, anchored at its first frame, never taken from an earlier movie: its frames are a function of its request alone (a Record and its reproduction from the settings file); 0 = an earlier movie's basis that holds the frame is used (faster in live, a few ADU apart)" },
         { "x", 0, "FOV centre x, world um (XY stage position)" },
         { "y", 0, "FOV centre y, world um" },
         { "z", 0.5, "Z stage: focal-plane height above the coverslip, um (as the ZStage device; it starts at 0.5)" },
         { "size", 256, "FOV width, pixels (1..4096, up to 16384 in strips; the height too unless height is set)" },
         { "height", 0, "FOV height, pixels (1..4096, up to 16384 in strips; 0 = size: a square FOV)" },
         { "frames", 1000, "number of frames" },
         { "exposure-ms", 50, "frame duration, ms (simulated time per frame)" },
         { "start-sec", 60, "simulated time of the first frame after the illumination starts, s (60: past the dSTORM initial ON phase, near steady state)" },
         { "drift-xy-speed-nm-per-sec", 0, "SampleHolder.DriftXySpeedNmPerSec: directed sample drift, mean xy speed, nm/s (0 = none)" },
         { "drift-z-speed-nm-per-sec", 0, "SampleHolder.DriftZSpeedNmPerSec: directed sample drift, mean z speed, nm/s (its direction: drift-z-direction)" },
         { "drift-xy-angle-deg", -1, "SampleHolder.DriftXyAngleDeg: direction of the xy drift, deg from +x (-1 = random per seed; advanced)" },
         { "drift-z-direction", 0, "SampleHolder.DriftZDirection: direction of the z drift, 1 = away from the coverslip, -1 = towards it, 0 = random per seed (advanced)" },
         { "drift-xy-angle-wander-deg", 180, "SampleHolder.DriftXyAngleWanderDeg: the xy direction swings slowly within +/- this, deg (180 = any direction; advanced)" },
         { "drift-z-angle-wander-deg", 90, "SampleHolder.DriftZAngleWanderDeg: the z drift swings within +/- this, deg: speed x cos(angle), 90 = between full speed and still, 180 = also back (advanced)" },
         { "drift-speed-wander-pct", 0, "SampleHolder.DriftSpeedWanderPct: how much the xy and z drift strengths fluctuate, % RMS of the mean (advanced)" },
         { "drift-wander-time-sec", 60, "SampleHolder.DriftWanderTimeSec: how slowly direction and strength wander (correlation time), s (advanced)" },
         { "drift-xy-nm-per-sqrt-sec", 0, "SampleHolder.DriftXyNmPerSqrtSec: random-walk drift on top, RMS nm per axis after 1 s (advanced)" },
         { "drift-z-nm-per-sqrt-sec", 0, "SampleHolder.DriftZNmPerSqrtSec: random-walk drift in z, RMS nm after 1 s (advanced)" },
         { "pixel-nm", 100, "pixel size, nm" },
         { "background-per-sec", 0, "SampleHolder.BackgroundPhotonsPerSec (photons/pixel/s at the camera, x the QE at the emission filter centre)" },
         { "na", 1.4, "Objective.NA: numerical aperture" },
         { "focus-um", 0, "CellField.FocusHeightUm (focus offset added to z)" },
         { "z-range-um", 7.0, "CellField.ZRangeUm: dyes within +/- z-range/2 of the focal plane are rendered (0 = all)" },
         { "specimen", 0, "SampleHolder: the mounted specimen (0 = CellField, 1 = Nanorulers, 2 = Beads: only the fiducial beads, 3 = Slide: a fluorescent slide, the slide-* options, 4 = TestTarget: the test specimen, the tt-* options; data/specimens.json; names accepted)" },
         { "mode", -1, "fallback label mode for every target whose <prefix>-mode is -2 (Global): 0 dSTORM, 1 PALM, 2 DNA-PAINT, 3 WideField; -1 None (each target's own; names accepted). Each target has its own mode (<prefix>-mode); Micro-Manager has no experiment-wide mode since issue 15" },
      };
      // Each target's label (data/specimens.json; Micro-Manager: the specimen device's <Row>_* rows, Fluorophores):
      // <prefix>-dye, -mode, -label-pct, -imager-nm, -orient*, -wobble-deg, -motion, and for a target with a linkage
      // model (library.json linkagePresets.defaults) -binder, -binder-nm, -binder-flex-nm, -linker-min-nm,
      // -linker-max-nm. The default dye: the target's typical dye in the library's default mode, or None for a target
      // with defaultNone (the lamina: off until labelled; JS targetLabelOptions).
      for (int s = 0; s < TargetCount(); ++s)
      {
         const TargetData& tg = TargetAt(s);
         const TargetText& T = TextOf(tg);
         const std::string P = tg.prefix, D = std::string(T.dev) + "." + T.row;
         std::string pcts;
         for (int m = 0; m < MODE_COUNT; ++m)
         {
            char b[64];
            std::snprintf(b, sizeof b, "%s%s %g", m ? ", " : "", DyeModeNames()[static_cast<size_t>(m)].c_str(), tg.typicalPct[m]);
            pcts += b;
         }
         v.push_back({ keep(P + "-dye"), static_cast<double>(tg.defaultNone ? DyeNoneChoice() : tg.typicalDye[DefaultDyeMode()]),
                       keep(D + "_Label: a library dye, Dye1..Dye3, or None (no label: the target is off); -1 Typical = " + T.what +
                            " typical dye in their mode (data/dyes/library.json typicalLabels; names accepted)") });
         v.push_back({ keep(P + "-mode"), -1,
                       keep(D + "_Mode: -1 DyeDefault = the dye's default (Typical: the library's default mode), -2 Global = the mode option, 0 dSTORM, 1 PALM, 2 DNA-PAINT, 3 WideField (names accepted)") });
         v.push_back({ keep(P + "-label-pct"), -1,
                       keep(D + "_LabelingPct: " + T.sites + " (0: none, the target is off); -1 = the target's typical % in its mode (typicalLabels: " + pcts + ")") });
         // The target's default imager concentration and DNA-PAINT binding kinetics (data/specimens.json paint:
         // microtubules 1 nM, pores 2.5 nM, docking strands 20 nM; estimates).
         v.push_back({ keep(P + "-imager-nm"), tg.paintImagerNm,
                       keep(D + "_ImagerNanoMol: DNA-PAINT imager concentration, nanomolar (binding rate k_on x c; the free imager adds a uniform background -- taken as constant: no depletion by binding or bleaching, no exclusion from cells)") });
         v.push_back({ keep(P + "-paint-kon"), tg.paintKonPerMPerSec,
                       keep(D + "_KonPerMolarPerSec: DNA-PAINT imager association rate k_on, /M/s (the target's docking sequence; data/specimens.json paint)") });
         v.push_back({ keep(P + "-paint-on-sec"), tg.paintOnSec,
                       keep(D + "_BoundTimeSec: DNA-PAINT mean bound time of an imager, s (exponential; half-time = ln 2 x this; data/specimens.json paint)") });
         v.push_back({ keep(P + "-orient"), 0,
                       keep(D + "_Orientation: 0 Free (isotropic), 1 Fixed, 2 Random (no effect on the image yet)") });
         v.push_back({ keep(P + "-orient-polar-deg"), 90, keep(D + "_OrientPolarDeg: Fixed dipole angle from " + T.axis) });
         v.push_back({ keep(P + "-orient-azimuth-deg"), 0,
                       keep(D + "_OrientAzimuthDeg: Fixed dipole azimuth about the axis, from the radial direction") });
         v.push_back({ keep(P + "-wobble-deg"), 0, keep(D + "_WobbleConeDeg: fast wobble cone half-angle (Fixed, Random)") });
         v.push_back({ keep(P + "-motion"), 0, keep(D + "_Motion: 0 Static (single-particle tracking: future)") });
         if (tg.linkageDefault < 0)
            continue;
         std::string list;
         for (size_t i = 0; i < LinkagePresetIds().size(); ++i)
            list += (i ? ", " : "") + std::to_string(i) + " " + LinkagePresetIds()[i];
         const std::string def = LinkagePresetIds()[static_cast<size_t>(tg.linkageDefault)];
         v.push_back({ keep(P + "-binder"), static_cast<double>(tg.linkageDefault),
                       keep(D + "_Binder: how the dye is attached (data/dyes/library.json linkagePresets; default " + def + "): " + list +
                            " (0 Legacy = the structure's numbers before the linkage model; names accepted)") });
         v.push_back({ keep(P + "-binder-nm"), -1,
                       keep(D + "_BinderNm: the probe (binder) reaches this far from the binding site along the structure's axis, nm (-1 = the preset's)") });
         v.push_back({ keep(P + "-binder-flex-nm"), -1,
                       keep(D + "_BinderFlexNm: the probe's flexibility: its end lies uniformly in a ball of this radius about that point, nm (-1 = the preset's)") });
         v.push_back({ keep(P + "-linker-min-nm"), -1,
                       keep(D + "_LinkerMinNm: shortest chemical linker from the probe to the dye, nm (-1 = the preset's)") });
         v.push_back({ keep(P + "-linker-max-nm"), -1,
                       keep(D + "_LinkerMaxNm: longest linker, nm (the length is uniform in volume between the two, the direction uniform; -1 = the preset's)") });
      }
      const std::vector<ScopeOption> slots = {
         { "dye1.source", idx(DyeIds(), "AF647"), "Fluorophores.Dye1_Source: library dye of slot 1 (dye1.<field> overrides it)" },
         { "dye2.source", idx(DyeIds(), "mEos3.2"), "Fluorophores.Dye2_Source" },
         { "dye3.source", idx(DyeIds(), "mEGFP"), "Fluorophores.Dye3_Source" },
      };
      v.insert(v.end(), slots.begin(), slots.end());
      for (int nm : LaserLines())
         v.push_back({ keep("laser-" + std::to_string(nm)), nm == 640 ? kDefaultLaser640KW : 0.0,
                       keep("Lasers.Laser" + std::to_string(nm) + "KWcm2: " + std::to_string(nm) +
                            " nm laser intensity at the sample, kW/cm^2 (0 = off)") });
      const std::vector<ScopeOption> rest = {
         { "laser-custom-nm", 0, "wavelength of an extra laser line, nm (0 = none; not in Micro-Manager)" },
         { "laser-custom", 0, "its intensity, kW/cm^2" },
         { "light-preset", 0, "Lasers.Preset: auto (0, the default) = the light presets of the labelled targets' dyes in their modes combined: each laser line at its highest power over them, the filters of the one preset, or the multi-band set (light_path.json multiTarget) when the presets' filters differ; -1 = none (the laser/dichroic/filter options as given); or a preset name/index (data/dyes/light_path.json presets). A preset sets every laser-*, ex-filter, dichroic and em-filter the spec does not give." },
         { "illum-profile", 1, "Lasers.IlluminationProfile: the cross-section of the beam, 0 Flat, 1 Gaussian (the default), 2 FlatTop (a soft-edged disc; names accepted)" },
         { "illum-fwhm", 100, "Lasers.IlluminationFwhmPct: the FWHM of the beam (Gaussian, FlatTop), % of the field of view's longer side (its width when square)" },
         { "illum-bfp", 0, "Lasers.BfpPosition: the laser spot in the back focal plane, from its centre (0, epi) to the critical angle (1); between: HILO, above: TIRF up to the pupil edge NA / n_medium (beyond it no light reaches the sample). Unset: that of the light preset (DNA-PAINT: HILO; the nanorulers: TIRF)" },
         { "illum-geometry", 0, "deprecated, ignored (was Lasers.IlluminationGeometry: Epi; illum-bfp replaces it)" },
         { "sim-type", 0, "Lasers.Pattern: structured illumination, the light as coherent beams in the back focal plane (spec/ALGORITHM.md \"Structured illumination\"): 0 Off (one beam at illum-bfp), 1 SIM2D (two beams at +-illum-bfp, 3 phases x 3 angles), 2 SIM3D (+ the centre beam, 5 phases x 3 angles), 3 LatticeSIM2D (+-x, +-y, 9 phases), 4 LatticeSIM3D (+ the centre, 13 phases stepped 2:3), 5 Custom (the beam matrix alone); the BFP light maps (spec/ALGORITHM.md \"BFP light maps\", bfp-maps): 6 LightSheet (an inclined light sheet: an elliptical spot at illum-bfp, sheet-thickness-um x sheet-width-um), 7 RingTIRF (the spot at illum-bfp turned once round per exposure), 8 Maps (bfp-maps alone; empty: the one beam as a map); 9 CSLM (confocal laser scanning, spec/ALGORITHM.md \"Confocal laser scanning (CSLM) excitation\": a focused spot of NA x cslm-fill scanned over cslm-fov-um, the camera taking what it swept in each exposure; cslm-*); names accepted. The pattern's phase and angle step with the frame (the frame program); the kinetics run on the cycle mean (the beams' incoherent sum)" },
         { "sim-polarization", 0, "Lasers.PatternPolarization: every beam's polarization, 0 S (perpendicular to its plane of incidence: full fringe contrast, the lattice's orthogonal pairs; LatticeSIM3D's centre beam linear diagonal under S and P), 1 P, 2 Circular, 3 LinearX (the pupil field along the lab x axis), 4 Unpolarized (the mean of the S and P patterns); names accepted" },
         { "sim-anchor", 0, "Lasers.PatternAnchor: the plane the beams are in phase at, which the pattern's axial structure is fixed to: 0 Focus (a grating or SLM conjugate to the focal plane: the fringes move with the focus and the sample moves through them, by the stage or the objective alike), 1 Coverslip (the fringes fixed to the sample: an illumination that does not move with the focus); the evanescent decay is from the coverslip either way; names accepted" },
         { "sim-phases", 0, "Lasers.PatternPhases: phase steps per angle (0 = the type's: 3, 5, 9, 13)" },
         { "sim-angles", 0, "Lasers.PatternAngles: pattern orientations per cycle, 180 / n degrees apart (0 = the type's: 3 for SIM2D/SIM3D, 1 for the lattices)" },
         { "sim-order", 0, "Lasers.PatternOrder: the frame program's order, 0 AngleMajor (every phase of an angle, then the next angle), 1 PhaseMajor; names accepted" },
         { "sim-angle0-deg", 0, "Lasers.PatternAngle0Deg: the first orientation, degrees from the x axis" },
         { "sim-phase0", 0, "Lasers.PatternPhase0: added to the phase index (fractional allowed): the pattern's starting phase. The phase matrix (Lasers.PatternPhaseMatrix, keys sim-pair-phase.<s>.<k>: the phase difference in degrees between opposing beam pair k's beams at state s = angle x phases + phase; default the program's, which includes this) replaces it for the pairs it gives" },
         { "sim-centre-amp", 1, "Lasers.PatternCentreAmp: the centre beam's field amplitude over the side beams' (SIM3D, LatticeSIM3D; estimate)" },
         { "sim-phase-drift-turns-per-sqrt-sec", 0, "Lasers.PatternPhaseDriftTurnsPerSqrtSec: each beam's phase takes a random walk, this its RMS after 1 s (turns; per seed and frame, as the sample drift)" },
         { "sim-phase-drift-turns-per-sec", 0, "Lasers.PatternPhaseDriftTurnsPerSec: each beam's phase drifts at its phase step x this (turns/s): the pattern slides along its stepping direction" },
         { "tube-length-mm", 200, "Objective.TubeLengthMm: the tube lens' focal length; the objective's focal length is it over the magnification, the pupil's radius that x NA (a beam's spot size and tilt map to the sample through it)" },
         { "magnification", 100, "Objective.Magnification: the objective's (the pupil geometry; the pixel size stays pixel-nm)" },
         { "bfp-slots", 0, "Lasers.BfpSlots: the BFP light maps' time slots per cycle (t = (s + 0.5) / slots; 0 = 64 when a map depends on t, else 1)" },
         { "bfp-cycle-frames", 0, "Lasers.BfpCycleFrames: the maps' cycle in frames: 0 = the whole cycle in every exposure (the slots add up: a scan within the exposure), n = the cycle spans n frames (slot s lit in frame s n / slots: stepped, as SIM)" },
         { "bfp-z-sample-um", 12, "Renderer.BfpZSampleUm: the maps' light is computed this far from the focal plane (propagating) or the coverslip (evanescent); beyond, its end plane carries on along the light's mean direction" },
         { "bfp-samples-per-period", 12, "Renderer.BfpSamplesPerPeriod: the BFP light maps' sampling, samples per the light's finest period: laterally over the field of view (the window beyond at most 6), along z per axial beat and evanescent decay, and 512 x this / 6 pupil samples across where lit light meets a hard edge (Quality Fast 6, Realistic 12, Exhaustive 24); a field of view too fine for the memory is sampled coarser (the setup's maps note says so)" },
         { "bfp-map-px", 512, "the Microscope view's BFP drawing, pixels per side (over 1.1 x the pupil); no Micro-Manager row (MM has no such readout)" },
         { "sheet-thickness-um", 3, "Lasers.SheetThicknessUm: the LightSheet type's thickness, FWHM across the beam (estimate)" },
         { "sheet-width-um", 0, "Lasers.SheetWidthUm: the LightSheet type's width along y, FWHM (0 = the beam's, illum-fwhm)" },
         { "cslm-fov-um", 0, "Lasers.ScanFieldUm: the CSLM type's scan field, the side of a square centred on the optical axis, um (0 = the camera's field of view). The laser setting is the irradiance averaged over it" },
         { "cslm-pixel-nm", 100, "Lasers.ScanPixelNm: the CSLM type's scan pixel: the line spacing and the step along a line, nm (estimate: Nyquist for a high-NA spot)" },
         { "cslm-dwell-us", 2, "Lasers.ScanDwellUs: the CSLM type's pixel dwell time, us: the spot moves one scan pixel per dwell along a line (estimate: a typical galvo scan)" },
         { "cslm-flyback-us", 10, "Lasers.ScanFlybackUs: the CSLM type's line flyback, us, the spot dark (estimate)" },
         { "cslm-fill", 1, "Lasers.ScanFill: the CSLM type's pupil fill: the excitation NA is this x the objective's NA (angles past the critical angle of the medium dropped)" },
         { "cslm-pinhole-au", 1, "EmissionPath.PinholeAU: the CSLM type's confocal pinhole, Airy units (1 AU = 1.22 lambda_em / NA across, in the sample) in front of the camera, descanned and re-scanned at the same place (spec/ALGORITHM.md \"CSLM pinhole\"): the out-of-focus fluorescence is rejected; 0 = no pinhole (the camera takes all the light the scan excites). Only under CSLM" },
         { "cslm-rescan", 1, "EmissionPath.RescanMagnification: the CSLM pinhole's re-scan magnification M (0.25..5; spec/ALGORITHM.md \"CSLM pinhole\"): the light through the pinhole is re-scanned onto the camera M times as far as the spot moves, so a dye's image is sharper (M 2: ~sqrt 2, re-scan confocal) and M times larger; 1 = the image where it came from. The pixel size (pixel-nm) is the sample's: Micro-Manager and the viewer divide the optics' by M. Only under CSLM with a pinhole" },
         { "frame0", 0, "the movie's first frame's index in the sample's frame sequence (the frame program: a live producer passes its running counter here; a stack starts at 0). Not a user setting" },
         { "chamber-height-um", 100, "Lasers.ChamberHeightUm: depth of the imager solution over the coverslip (estimate: a tape/flow chamber), um; the DNA-PAINT free-imager background is its column integral of the excitation (epi: all of it; HILO: the sheet; TIRF: ~ the penetration depth)" },
         { "ex-filter", idx(ExcitationFilterIds(), DefaultExcitationFilter()), "ExcitationFilter: laser clean-up filter in front of the dichroic; each laser line is scaled by its transmission there (names accepted)" },
         { "ex-lo-nm", 635, "ExcitationFilter Custom band pass, low edge" },
         { "ex-hi-nm", 645, "ExcitationFilter Custom band pass, high edge" },
         { "dichroic", idx(DichroicIds(), DefaultDichroic()), "Dichroic: reflects the lasers (R = 1 - T), transmits the emission (names accepted)" },
         { "dichroic-edge-nm", 650, "Dichroic.CustomEdgeNm: the Custom dichroic's long-pass edge" },
         { "em-filter", idx(EmissionFilterIds(), DefaultEmissionFilter()), "EmissionFilter (names accepted)" },
         { "em-lo-nm", 657.5, "EmissionFilter.CustomLoNm: Custom band pass, low edge" },
         { "em-hi-nm", 694.5, "EmissionFilter.CustomHiNm: Custom band pass, high edge" },
         { "chunk-um", 26, "CellField.ChunkSizeUm" },
         { "occupancy", 0.70, "CellField.Occupancy" },
         { "cell-diam-min-um", 20, "CellField.CellDiameterMinUm" },
         { "cell-diam-max-um", 30, "CellField.CellDiameterMaxUm" },
         { "mt-density", 0.9, "CellField.MicrotubuleDensityPerUm2 (0: no microtubules, the target is off)" },
         { "npc-density", 8, "CellField.NuclearPoreDensityPerUm2: nuclear pores per um^2 of nuclear envelope (8: chosen by the user 2026-10-13, was 12; measured 5-8.6 of maeshima2006 and dultz2010; 0: no pores, the target is off; the pore geometry: p.npcMinDistNm, p.npcRadiusNm, p.npcRingSepNm, p.npcCornerSpreadNm)" },
         { "lamin-density", 2000, "CellField.NuclearLaminaDensityPerUm2: nuclear lamina points per um^2 of nuclear envelope (2000: estimate, 2026-10-27, was 50; 100 .. 10000 in the viewer and MM; 0: no lamina; it is unlabelled by default: lamin-dye None; p.laminNpcExclNm: no point within half of it of a pore centre, default 40 nm)" },
         { "packing", 1, "CellField.Packing (1 on, 0 off)" },
         { "origami-design", 0, "Nanorulers.Design: the DNA-origami design (data/origami/designs.json; names accepted)" },
         { "origami-spacing-nm", 80, "Nanorulers.SpacingNm: lattice step between neighbouring spots, nm; the body grows with it (a rod keeps 20 nm ends; the UIs offer 640-5)" },
         { "origami-density", kOrigamiDensity, "Nanorulers.DensityPerUm2: molecules per um^2 before the minimum spacing thins them" },
         { "origami-min-spacing-nm", kOrigamiMinSpacingNm, "Nanorulers.MinSpacingNm: no two molecule centres closer than this, nm (0 = no thinning)" },
         { "origami-bend", 1, "Nanorulers.Bending: 1 = the design's in-plane worm-like-chain bending, 0 = rigid" },
         { "origami-lp-nm", kOrigamiLpNm, "Nanorulers.PersistenceLengthNm: bending persistence length, nm (estimate; measured helix bundles 0.74-8.2 um)" },
         { "origami-strands-per-spot", kOrigamiStrandsPerSpot, "Nanorulers.StrandsPerSpot: ring positions 0..N-1 of every spot carry a docking strand (the nanoruler has 5, a 2D origami 1)" },
         { "origami-attach-nm", kOrigamiAttachNm, "Nanorulers.AttachHeightNm: the rod's bottom above the glass, nm" },
         { "origami-linker-nm", kOrigamiLinkerNm, "Nanorulers.LinkerNm: the dye lies within this distance of its strand's anchor, outward, nm" },
         { "origami-roll", 0, "Nanorulers.Roll: 0 Uniform (each rod landed at a random roll about its axis), 1 Fixed (origami-roll-deg; names accepted)" },
         { "origami-roll-deg", 0, "Nanorulers.RollDeg: the fixed roll, deg" },
         { "origami-heights", 0, "Nanorulers.KeepHeights: 0 = 2D (every strand at the rod axis height), 1 = the ring's heights (3D)" },
         // ---- fiducial beads on any sample (Micro-Manager: Fiducials; core params fid*, imaging/BeadMovie.h; data/fiducials) ----
         { "fid-type", idx(FiducialTypeIds(), FiducialDefaults().type), keep([] {
              std::string h = "Fiducials.Type: the bead (data/fiducials/types.json; names accepted): ";
              for (size_t i = 0; i < FiducialTypeIds().size(); ++i)
                 h += (i ? ", " : "") + std::to_string(i) + " " + FiducialTypeIds()[i];
              return h;
           }()) },
         { "fid-density", FiducialDefaults().densityPerUm2, "Fiducials.DensityPerUm2: beads per um^2 of coverslip, placed at random (Poisson; 0 = no beads)" },
         { "fid-diameter-nm", -1, "Fiducials.DiameterNm: mean bead diameter, nm (brightness ~ d^3; the image is the PSF of the solid sphere); -1 = the type's product size (FluoSpheres orange / red / dark red 200 nm, the others 100 nm)" },
         { "fid-diameter-cv-pct", FiducialDefaults().diameterCvPct, "Fiducials.DiameterCvPct: bead-to-bead diameter spread, % (normal; estimate)" },
         { "fid-height", static_cast<double>(IndexOf(ScopeFiducialHeightNames(), FiducialDefaults().height)), "Fiducials.Height: 0 Coverslip (on the glass), 1 OnTop (on the sample's surface), 2 Layer (anywhere in a gel layer of fid-layer-um, outside the cells; names accepted)" },
         { "fid-layer-um", FiducialDefaults().layerUm, "Fiducials.LayerUm: the gel layer's thickness, um (Layer)" },
         { "fid-psf-z-range-um", 14.0, "Fiducials.PsfZRangeUm: span of the beads' PSF z stack, um (a bead far off focus, on top of the cells or in a gel, keeps its defocused image; the molecules': psf-z-range-um)" },
         { "fid-clumps-as-one", 1, "Renderer.BeadClumpsAsOne: 1 = a clump of beads is drawn as one bead of their volume at their centre of mass with their light (Quality Fast, Realistic), 0 = each bead (Exhaustive)" },
         { "fid-far-defocus", 1, "Fiducials.FarDefocus: 1 = a bead beyond its PSF stack is a blur growing with the defocus (a Gaussian matched to the stack's last plane, faded in over its last 0.5 um), 0 = not drawn (faster with many far beads)" },
         { "fid-aggregation-pct", 0, "Fiducials.AggregationPct: the chance a bead is stuck to the next one, % (0-90): clumps of touching beads, n beads with probability (1 - p) p^(n-1), mean 1 / (1 - p); fid-density counts beads (estimate)" },
         { "fid-bleach-half-sec", FiducialDefaults().bleachHalfSec, "Fiducials.BleachHalfTimeSec: a bead's fluorescence half-time at fid-bleach-ref-kwcm2 at its dye's excitation peak, s (estimate: 288 s; ~ 1 / the excitation; gold and nanodiamonds do not bleach; 0 = no bleaching)" },
         { "fid-bleach-ref-kwcm2", FiducialDefaults().bleachRefKWcm2, "Fiducials.BleachRefKWcm2: the intensity the half-time is given at, kW/cm^2" },
         { "fid-dyes", -1, "Fiducials.DyeCount: equivalent dyes (eps 1e5, QY 0.5) per bead of the type's reference diameter, every component (-1 = the type's, fitted to balinovic2019)" },
         { "fid-blocking-od", 8, "Fiducials.BlockingOD: the emission path (dichroic ~OD 2 x emission filter ~OD 6 at the laser line; estimate) blocks a laser line by at least this optical density: gold's scattered laser light (ideal filters would block it fully)" },
         // ---- the fluorescent slide (specimen 3; Micro-Manager: FluorescentSlide; photons/SlideEmission.h) ----
         { "slide-thickness-um", 5, "FluorescentSlide.ThicknessUm: the dye layer's thickness on the coverslip, um" },
         { "slide-dye", 0, keep([] {
              std::string h = "FluorescentSlide.Dye: the layer's dye (names accepted): 0 Mix (TetraSpeck's four components, "
                              "blue, green, orange and dark red, each at slide-conc-micromolar as equivalent dyes: eps 1e5, QY 0.5), "
                              "then a library dye's main state:";
              for (size_t i = 1; i < SlideDyeNames().size(); ++i)
                 h += (i > 1 ? ", " : " ") + std::to_string(i) + " " + SlideDyeNames()[i];
              return h;
           }()) },
         { "slide-conc-micromolar", 10, "FluorescentSlide.ConcentrationMicroMolar: each dye's concentration in the layer, uM (estimate)" },
         // ---- the test specimen (specimen 4; Micro-Manager: TestTarget; engine/structure/testtarget.h) ----
         { "tt-polarity", 0, "TestTarget.Polarity: 0 Positive (chrome patterns on clear glass, Thorlabs R1L1S1P), 1 Negative (the chrome layer inverted, R1L1S1N; the test zone's 3D items stay chrome; names accepted)" },
         { "tt-site-spacing-nm", 20, "TestTarget.SiteSpacingNm: the chrome's single-molecule sites (its target labelled), nm apart on the chrome (a jittered lattice; along lines thinner than it; on the 3D items' surfaces)" },
         { "slide-bleach-half-sec", 900, "FluorescentSlide.BleachHalfTimeSec: the layer's fluorescence half-time at 1 kW/cm^2 at its dye's excitation peak, s (~ 1 / the excitation; 0 = no bleaching; estimate)" },
         { "camera-preset", idx(CameraIds(), DefaultCamera()), "Camera.CameraPreset: Kinetix22, iXonUltra897, Custom (names accepted; data/dyes/cameras.json)" },
         { "qe-curve", -1, "Camera.QeCurve: QE(lambda) of a camera (index/name), -1 = the preset's, Custom = flat at qe" },
         { "qe", 0.85, "Camera.QuantumEfficiency (the flat QE of the Custom curve)" },
         { "camera-type", -1, "Camera.CameraType: -1 = the preset's, 0 sCMOS, 1 EMCCD" },
         { "dark-per-sec", 1.03, "Camera.DarkCurrentElectronsPerSec" },
         { "gain", 0.25, "Camera.GainElectronsPerADU (electrons per ADU)" },
         { "offset", 100, "Camera.OffsetADU" },
         { "offset-std", 0.5, "Camera.OffsetStdADU" },
         { "read-noise", 1.2, "Camera.ReadNoiseElectrons" },
         { "gain-std-pct", 0.5, "Camera.sCMOS_GainStdPctPerPixel (per-pixel gain spread, PRNU)" },
         { "read-noise-std-pct", 20, "Camera.sCMOS_ReadNoiseStdPctPerPixel" },
         { "em-gain", -1, "Camera.EMCCD_EmGain (EMCCD): -1 = the pre-amplifier sensitivity of the camera preset (1 e-/ADU when it has none) / gain, as the viewer and Micro-Manager derive it; > 0 sets it" },
         { "cic", 0.002, "Camera.EMCCD_CicElectrons (EMCCD clock-induced charge, e-/pixel/frame)" },
         { "bit-depth", 16, "Camera.BitDepth (EMCCD)" },
         { "modality", 0, "0 = Fluorescence (every label in its mode), 1 = BrightField (transmitted light; names accepted); the shorthand for light-epi / light-trans (Micro-Manager: the Lasers and TransmittedLamp shutters)" },
         { "light-epi", -1, "Lasers shutter: 1 open, 0 closed, -1 = from modality (open in Fluorescence)" },
         { "light-trans", -1, "TransmittedLamp shutter: 1 open, 0 closed, -1 = from modality (open in BrightField). Both open: fluorescence + BrightField through one camera; none: dark frames" },
         { "wf-upscale", 1, "Renderer.WideFieldUpscaling: mean-field grid cells per pixel, per axis (1-4)" },
         { "wf-plane-nm", 100, "Renderer.WideFieldZPlaneNm: mean-field dye plane thickness, nm (25 until 2026-11-11; under TIRF at most a sixth of the light's decay depth)" },
         { "wf-kernel-um", 7, "mean-field PSF kernel radius cap, um" },
         { "mean-field-density-per-um2", 20, "Renderer.MeanFieldDensityPerUm2: a continuous population (WideField dyes, pre states, dSTORM initial ON) renders mean-field above this many emitting dyes per um^2 of the focal slab, per dye below" },
         { "mean-field-slab-nm", 500, "Renderer.MeanFieldSlabNm: that slab's thickness around the focal plane" },
         { "mean-field-max-emitters", 5000, "Renderer.MeanFieldMaxEmitters: and mean-field above this many emitting dyes in the z range (cost cap of the per-dye path)" },
         { "blink-binned-density-per-um2", 12.5, "Renderer.BlinkBinnedDensityPerUm2: a frame's blinks render binned (approximate SMLM: the same events on a grid of blink-binned-upscale cells per pixel, FFT-convolved per PSF plane; the cost is per FOV area instead of per blink) above this many ON emitters per um^2 of the FOV, splatted one by one below" },
         { "blink-binned-max-emitters", 1e9, "Renderer.BlinkBinnedMaxEmitters: and binned above this many ON emitters in the frame" },
         { "blink-mean-field-density-per-um2", 1e9, "Renderer.BlinkMeanFieldDensityPerUm2: a frame's blinks render mean-field (no events drawn: every dye's expected ON time in the frame from its kinetics x the dye density, convolved once; the blinking itself is lost, only shot noise stays) above this many expected ON emitters per um^2 of the focal slab (mean-field-slab-nm); 1e9 = never" },
         { "blink-mean-field-max-emitters", 1e9, "Renderer.BlinkMeanFieldMaxEmitters: and mean-field above this many expected ON emitters in the z range; 1e9 = never" },
         { "blink-binned-upscale", 2, "Renderer.BlinkBinnedUpscale: the binned grid's cells per pixel, per axis (a divisor of the PSF oversampling; the position is snapped to +-half a cell)" },
         { "bf-quality", 3, "Renderer.BrightFieldQuality: speed vs precision, 1 (fast) .. 4 (precise); sets the four below unless given" },
         { "bf-sources", 0, "Renderer.BrightFieldSources: condenser source points (0 = from bf-quality: 6/12/24/48)" },
         { "bf-upscale", 0, "Renderer.BrightFieldUpscaling: optical grid cells per pixel, per axis (a minimum, raised to keep the grid pitch <= lambda / 4n; 0 = from bf-quality: 1)" },
         { "bf-sub", 0, "Renderer.BrightFieldGeometrySamples: geometry samples per grid cell side (0 = from bf-quality: 1/1/2/2)" },
         { "bf-slice-um", -1, "Renderer.BrightFieldSliceUm: multislice step, um; 0 = one thin slice (-1 = from bf-quality: 0/0.5/0.5/0.25)" },
         { "bf-margin-um", 0, "BrightField grid margin around the FOV, um (0 = from bf-quality: 3-5)" },
         { "bf-condenser-na", 0.4, "TransmittedLamp.CondenserNA: illumination NA (0 = coherent)" },
         { "bf-wavelength-nm", 550, "TransmittedLamp.WavelengthNm: illumination wavelength (the camera QE is read there)" },
         { "bf-photons-per-px-per-sec", 80000, "TransmittedLamp.IntensityPhotonsPerPxPerSec: empty-field photons per pixel per second" },
         { "bf-aberrations", 1, "TransmittedLamp.UseObjectiveAberrations: 1 = the PSF's Zernike aberrations in the detection pupil, 0 = none" },
         { "bf-n-medium", 1.337, "CellField.IndexMedium: refractive index of the medium (BrightField; the critical angle of illum-bfp)" },
         { "bf-n-cytoplasm", 1.35, "CellField.IndexCytoplasm" },
         { "bf-n-nucleus", 1.35, "CellField.IndexNucleus" },
         { "bf-n-microtubule", 1.48, "CellField.IndexMicrotubule (12.5 nm tubes)" },
         { "bf-absorption-per-um", 0, "CellField.AbsorptionPerUm: intensity absorption of cell material, 1/um (unstained: 0)" },
         { "immersion-index", 1.518, "Objective.ImmersionIndex (PSF and collection efficiency)" },
         { "psf-model", 3, "Renderer.PsfModel: 0 = Gaussian, 3 = GibsonLanniZernike (names accepted; 1/2 need the adapter's JVM)" },
         { "psf-zernike-preset", 9, "Objective.ZernikePreset: index or name (0 None ... 9 MixedRealisticObjective ... 12)" },
         { "psf-mask", 0, "pupil mask: 0 = None, 1 = DoubleHelix (names accepted; not in Micro-Manager)" },
         { "psf-mask-modes", 5, "double-helix Gauss-Laguerre modes (2-8)" },
         { "psf-mask-waist", 1.0, "double-helix waist, pupil radii" },
         { "psf-oversampling", 6, "Renderer.PsfOversampling: kernel samples per camera pixel, per axis (1-16)" },
         { "psf-max-sample-nm", 15, "Renderer.PsfMaxSampleNm: the kernel's samples are made no finer than needed to keep them at most this far apart, nm: samples per pixel = min(psf-oversampling, ceil(pixel / this)) (Quality Fast 30, Realistic 15, Exhaustive 0 = no cap)" },
         { "psf-kernel-half-width-nm", 7000, "Objective.PsfKernelHalfWidthNm (a minimum: grown to 3x the Rayleigh radius)" },
         { "psf-z-range-um", 7.0, "Objective.PsfZRangeUm: span of the PSF z stack" },
         { "psf-z-step-um", 0.1, "Objective.PsfZStepUm: PSF z plane spacing" },
         { "psf-sample-index", 1.518, "SampleHolder.PsfSampleIndex: sample refractive index (Gibson-Lanni)" },
         { "psf-working-distance-um", 150, "Objective.WorkingDistanceUm (Gibson-Lanni ti0)" },
         { "psf-sample-depth-nm", 0, "SampleHolder.PsfSampleDepthNm: emitter depth below the coverslip (Gibson-Lanni)" },
         { "psf-pupil-samples", 0, "Renderer.PsfPupilSamples: pupil samples per axis of the PSF evaluation (0 = as the window needs; 64 = webSMLM)" },
         { "psf-halo-cut", 3e-6, "Renderer.PsfHaloCut: blink splats leave out camera pixels below this share of the emitter's photons (Quality Fast 1e-5, Realistic 3e-6, Exhaustive 0 = the whole kernel; WideField keeps the whole kernel)" },
         { "psf-interp", 2, "Renderer.PsfInterp: 0 Nearest, 1 Linear, 2 Cubic, 3 Fft (names accepted)" },
         { "blink-min-photons", 50, "Renderer.BlinkMinPhotons: a blink with fewer detected photons than this in a frame is not splatted in that frame (Quality Fast 100, Realistic 50, Exhaustive 0); binned and mean-field frames and continuous dyes keep every one" },
         { "sim-frame-pattern-continuous", 0, "Renderer.PatternOnContinuousDyes: under a structured pattern, the blink modes' continuous dyes (dSTORM's initial ON, PALM's pre state) lit by each frame's pattern (1, Quality Exhaustive) or by the cycle mean (0, Fast and Realistic: one mean-field scene, as without a pattern, ~6x faster live); the blinks and WideField dyes always take the frame's pattern, and the kinetics run on the cycle mean either way" },
      };
      v.insert(v.end(), rest.begin(), rest.end());
      for (const ScopeOption& x : v)
         if (!PartOf(x.name))
            throw std::runtime_error(std::string("ScopeMovie.cpp: option '") + x.name + "' has no part (PartOf)");
      return o;
   }();
   return t;
}

// The option names whose values may be given by name, and the names.
const std::vector<std::string>* OptionNames(const std::string& name)
{
   static const std::map<std::string, std::vector<std::string>> names = [] {
      std::map<std::string, std::vector<std::string>> m;
      std::vector<std::string> lightPresets = { "auto" };
      for (const std::string& id : LightPresetIds())
         lightPresets.push_back(id);
      m["modality"] = { "Fluorescence", "BrightField" };
      m["psf-model"] = { "Gaussian", "RichardsWolf", "GibsonLanni", "GibsonLanniZernike" };
      m["psf-mask"] = { "None", "DoubleHelix" };
      m["psf-interp"] = { "Nearest", "Linear", "Cubic", "Fft" };
      m["psf-zernike-preset"] = ZernikePresetNames();
      for (int s = 0; s < TargetCount(); ++s)
      {
         const std::string P = TargetAt(s).prefix;
         m[P + "-dye"] = DyeChoices();
         m[P + "-mode"] = DyeModeNames();
         m[P + "-orient"] = { "Free", "Fixed", "Random" };
         m[P + "-motion"] = { "Static" };
         if (TargetAt(s).linkageDefault >= 0)
            m[P + "-binder"] = LinkagePresetIds();
      }
      m["mode"] = DyeModeNames();
      m["specimen"] = SpecimenIds();
      m["origami-design"] = OrigamiDesignIds();
      m["origami-roll"] = { "Uniform", "Fixed" };
      m["fid-type"] = FiducialTypeIds();
      m["fid-height"] = ScopeFiducialHeightNames();
      m["slide-dye"] = SlideDyeNames();
      m["tt-polarity"] = { "Positive", "Negative" };
      for (const char* k : { "dye1.source", "dye2.source", "dye3.source" })
         m[k] = DyeIds();
      m["ex-filter"] = ExcitationFilterIds();
      m["dichroic"] = DichroicIds();
      m["em-filter"] = EmissionFilterIds();
      m["light-preset"] = lightPresets;
      m["camera-preset"] = CameraIds();
      m["qe-curve"] = CameraIds();
      m["camera-type"] = { "sCMOS", "EMCCD" };
      m["illum-geometry"] = { "Epi" };
      m["illum-profile"] = IlluminationProfileNames();
      m["sim-type"] = SimTypeNames();
      m["sim-polarization"] = SimPolarizationNames();
      m["sim-order"] = SimOrderNames();
      m["sim-anchor"] = SimAnchorNames();
      return m;
   }();
   auto it = names.find(name);
   return it == names.end() ? nullptr : &it->second;
}

// "zern.<j>", j = 0..27: Zernike coefficient j in waves, replacing the
// preset's. Returns j, or -1.
int ZernikeKeyIndex(const std::string& name)
{
   if (name.compare(0, 5, "zern.") != 0 || name.size() < 6 || name.size() > 7)
      return -1;
   int j = 0;
   for (size_t i = 5; i < name.size(); ++i)
   {
      if (name[i] < '0' || name[i] > '9')
         return -1;
      j = j * 10 + (name[i] - '0');
   }
   return j < static_cast<int>(kNumZernike) ? j : -1;
}

} // namespace

// "beam.<j>.<column>", j = 0..63, column one of BeamColumnNames (ux uy spot tiltX tiltY amp phase pol ellip phaseStep
// nm): the beam matrix's entry (Lasers.Beams), laid over the type's beam j. Returns j (and the column), or -1.
int BeamKeyIndex(const std::string& name, int* column)
{
   if (name.compare(0, 5, "beam.") != 0)
      return -1;
   const size_t dot = name.find('.', 5);
   if (dot == std::string::npos || dot == 5 || dot + 1 >= name.size())
      return -1;
   int j = 0;
   for (size_t i = 5; i < dot; ++i)
   {
      if (name[i] < '0' || name[i] > '9')
         return -1;
      j = j * 10 + (name[i] - '0');
   }
   if (j > 63)
      return -1;
   const int c = IndexOf(BeamColumnNames(), name.substr(dot + 1));
   if (c < 0)
      return -1;
   if (column)
      *column = c;
   return j;
}

int PhaseKeyIndex(const std::string& name, int* pair)
{
   static const std::string kHead = "sim-pair-phase.";
   if (name.compare(0, kHead.size(), kHead) != 0)
      return -1;
   int a = -1, p = -1, *cur = &a;
   for (size_t i = kHead.size(); i < name.size(); ++i)
   {
      const char ch = name[i];
      if (ch == '.' && cur == &a && a >= 0)
      {
         cur = &p;
         continue;
      }
      if (ch < '0' || ch > '9' || *cur > 1000)
         return -1;
      *cur = (*cur < 0 ? 0 : *cur * 10) + (ch - '0');
   }
   if (a < 0 || p < 0 || a >= kMaxPhaseMatrixRows || p >= kMaxPhaseMatrixPairs)
      return -1;
   if (pair)
      *pair = p;
   return a;
}

namespace {

// A dye override key `<prefix>-dye.<field>` (structure = its index) or
// `dye<N>.<field>` (slot N - 1, structure -1). JS DYE_OVERRIDE.
struct OverrideKey
{
   int structure = -1, slot = -1;
   std::string field;
};
bool ParseOverrideKey(const std::string& k, OverrideKey& out)
{
   const size_t dot = k.find('.');
   if (dot == std::string::npos || dot + 1 >= k.size())
      return false;
   const std::string head = k.substr(0, dot), field = k.substr(dot + 1);
   for (char c : field)
      if (!((c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '-'))
         return false;
   out = OverrideKey();
   out.field = field;
   if (head.size() == 4 && head.compare(0, 3, "dye") == 0 && head[3] >= '1' && head[3] <= '3')
   {
      out.slot = head[3] - '1';
      return true;
   }
   if (head.size() > 4 && head.compare(head.size() - 4, 4, "-dye") == 0)
   {
      const std::string prefix = head.substr(0, head.size() - 4);
      for (char c : prefix)
         if (c < 'a' || c > 'z')
            return false;
      for (int s = 0; s < ISC_STRUCT_COUNT; ++s)
         if (prefix == StructurePrefix(s))
            out.structure = s;
      return true;   // an unknown prefix: a bad option (ScopeSpecSet)
   }
   return false;
}

bool IsNamedOption(const std::string& name)
{
   for (const ScopeOption& o : Options().opts)
      if (name == o.name)
         return true;
   return false;
}

} // namespace

const std::vector<ScopeOption>& ScopeMovieOptions()
{
   return Options().opts;
}

const std::vector<std::string>* ScopeOptionNames(const std::string& name)
{
   return OptionNames(name);
}

const char* ScopeOptionPart(const std::string& name)
{
   if (IsScopeTextOption(name) || PhaseKeyIndex(name, nullptr) >= 0)
      return "settings";   // the light in the back focal plane, the phase program: as sim-*
   if (name.compare(0, 2, "p.") == 0 && name.size() > 2)
      return "sample";
   if (ZernikeKeyIndex(name) >= 0 || BeamKeyIndex(name, nullptr) >= 0)
      return "instrument";
   OverrideKey ok;
   if (!IsNamedOption(name) && ParseOverrideKey(name, ok) && (ok.slot >= 0 || ok.structure >= 0) &&
       IndexOf(DyeFieldNames(), ok.field) >= 0)
      return "sample";
   return IsNamedOption(name) ? PartOf(name) : nullptr;
}

bool ScopeSpecSet(ScopeSpec& spec, const std::string& name, double value)
{
   if ((name.compare(0, 2, "p.") == 0 && name.size() > 2) || ZernikeKeyIndex(name) >= 0 ||
       BeamKeyIndex(name, nullptr) >= 0 || PhaseKeyIndex(name, nullptr) >= 0 || IsNamedOption(name))
   {
      spec[name] = value;
      return true;
   }
   OverrideKey ok;
   if (ParseOverrideKey(name, ok) && (ok.slot >= 0 || ok.structure >= 0) &&
       IndexOf(DyeFieldNames(), ok.field) >= 0)
   {
      spec[name] = value;
      return true;
   }
   return false;
}

const std::vector<ScopeTextOption>& ScopeTextOptions()
{
   static const std::vector<ScopeTextOption> v = {
      { "bfp-maps", "", "Lasers.BfpMaps: the back focal plane's light as maps over the pupil (spec/ALGORITHM.md \"BFP light maps\"): statements I = ...; phase = ...; pol = ...; ellip = ...; tiltX = ...; tiltY = ...; focus = ...; coherent = ...; T = ...; duty = ...; scanX = ...; scanY = ...; scanRot = ... in ux, uy, r, phi, nm, t and the light's numbers, ';' or newlines between them, img(\"file.tif\") a map image. Used under sim-type LightSheet, RingTIRF and Maps; empty = the type's own equations" },
   };
   return v;
}

bool IsScopeTextOption(const std::string& name)
{
   for (const ScopeTextOption& o : ScopeTextOptions())
      if (name == o.name)
         return true;
   return false;
}

bool ScopeSpecSetText(ScopeSpec& spec, const std::string& name, const std::string& value)
{
   if (!IsScopeTextOption(name))
      return false;
   spec.text[name] = value;
   return true;
}

std::string ScopeSpecGetText(const ScopeSpec& spec, const char* name)
{
   auto it = spec.text.find(name);
   if (it != spec.text.end())
      return it->second;
   for (const ScopeTextOption& o : ScopeTextOptions())
      if (!std::strcmp(o.name, name))
         return o.value;
   return std::string();
}

std::string ScopeQuoteText(const std::string& v)
{
   std::string o = "\"";
   for (char c : v)
   {
      if (c == '"' || c == '\\')
      {
         o += '\\';
         o += c;
      }
      else if (c == '\n')
         o += "\\n";
      else if (c != '\r')
         o += c;
   }
   return o + "\"";
}

double ScopeSpecGet(const ScopeSpec& spec, const char* name)
{
   auto it = spec.find(name);
   if (it != spec.end())
      return it->second;
   if (!std::strcmp(name, "z"))
      return ScopeDefaultZ(spec);
   for (const ScopeOption& o : Options().opts)
      if (!std::strcmp(o.name, name))
         return o.value;
   return 0.0;
}

int ScopeSpecimen(const ScopeSpec& spec)
{
   return static_cast<int>(ScopeSpecGet(spec, "specimen"));
}

std::vector<int> ScopeMountedStructures(const ScopeSpec& spec)
{
   std::vector<int> out;
   const int sp = ScopeSpecimen(spec);
   if (sp < 0 || sp >= static_cast<int>(SpecimenIds().size()))
      return out;
   const SpecimenData& d = SpecimenAt(sp);
   for (int t = d.firstTarget; t < d.firstTarget + d.targetCount; ++t)
      out.push_back(TargetAt(t).structure);
   return out;
}

std::vector<std::string> ScopeOrigamiDesignIds()
{
   return OrigamiDesignIds();
}

std::vector<std::pair<std::string, double>> ScopeSpecimenParams(const ScopeSpec& spec)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   std::vector<std::pair<std::string, double>> v = {
      { "specimen", O("specimen") }, { "origamiDesign", O("origami-design") }, { "origamiSpacingNm", O("origami-spacing-nm") },
      { "origamiDensity", O("origami-density") },
      { "origamiMinSpacingNm", O("origami-min-spacing-nm") }, { "origamiBend", O("origami-bend") },
      { "origamiLpNm", O("origami-lp-nm") }, { "origamiStrandsPerSpot", O("origami-strands-per-spot") },
      { "origamiAttachNm", O("origami-attach-nm") }, { "origamiLinkerNm", O("origami-linker-nm") },
      { "origamiRoll", O("origami-roll") }, { "origamiRollDeg", O("origami-roll-deg") },
      { "origamiHeights", O("origami-heights") },
      { "ttPolarity", O("tt-polarity") }, { "ttSiteSpacingNm", O("tt-site-spacing-nm") },
   };
   for (auto& kv : v)
   {
      auto it = spec.find("p." + kv.first);
      if (it != spec.end())
         kv.second = it->second;
   }
   return v;
}

const std::vector<std::string>& ScopeFiducialHeightNames()
{
   static const std::vector<std::string> v = { "Coverslip", "OnTop", "Layer" };   // = core FiducialHeight
   return v;
}

std::vector<std::pair<std::string, double>> ScopeFiducialParams(const ScopeSpec& spec)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   const int t = static_cast<int>(O("fid-type"));
   const bool known = t >= 0 && t < static_cast<int>(FiducialTypeIds().size());
   std::vector<std::pair<std::string, double>> v = {
      { "fidDensity", O("fid-density") },
      { "fidDiameterNm", O("fid-diameter-nm") >= 0 || !known ? O("fid-diameter-nm") : FiducialTypeAt(t).refDiameterNm },
      { "fidDiameterCvPct", O("fid-diameter-cv-pct") }, { "fidHeight", O("fid-height") }, { "fidLayerUm", O("fid-layer-um") },
      { "fidAggregationPct", O("fid-aggregation-pct") },
   };
   // The bead sample with no density or aggregation given: its own (data/specimens.json fiducials; MM and the viewer
   // set them at a mount).
   const int sp = ScopeSpecimen(spec);
   if (sp >= 0 && sp < static_cast<int>(SpecimenIds().size()))
   {
      const SpecimenData& d = SpecimenAt(sp);
      if (spec.find("fid-density") == spec.end() && !std::isnan(d.fiducialDensity))
         v[0].second = d.fiducialDensity;
      if (spec.find("fid-aggregation-pct") == spec.end() && !std::isnan(d.fiducialAggregationPct))
         v[5].second = d.fiducialAggregationPct;
   }
   for (auto& kv : v)
   {
      auto it = spec.find("p." + kv.first);
      if (it != spec.end())
         kv.second = it->second;
   }
   return v;
}

double ScopeDefaultZ(const ScopeSpec& spec)
{
   double z = 0.5;   // the ZStage's start (the options' default)
   for (const ScopeOption& o : Options().opts)
      if (!std::strcmp(o.name, "z"))
         z = o.value;
   if (ScopeSpecimen(spec) == ISC_SPECIMEN_BEADS)
   {
      // The bead sample: the beads' centre on the glass (their mean radius; Layer: the layer's middle).
      double d = 0, height = 0, layer = 0;
      for (const auto& kv : ScopeFiducialParams(spec))
      {
         if (kv.first == "fidDiameterNm") d = kv.second;
         if (kv.first == "fidHeight") height = kv.second;
         if (kv.first == "fidLayerUm") layer = kv.second;
      }
      return static_cast<int>(height) == 2 ? layer / 2 : std::max(0.0, d) / 2000.0;
   }
   if (ScopeSpecimen(spec) != ISC_SPECIMEN_NANORULERS)
      return z;
   IscParams* p = isc_params_new();
   for (const auto& kv : ScopeSpecimenParams(spec))
      isc_params_set(p, kv.first.c_str(), kv.second);
   double h[2] = { z, z };
   isc_origami_heights(p, h);
   isc_params_free(p);
   return h[0];
}

bool ScopeOptionValue(const std::string& name, const char* text, double& value)
{
   char* end = nullptr;
   value = std::strtod(text, &end);
   if (end != text && *end == 0)
      return true;
   // The special values: a target's Typical dye, its DyeDefault / Global mode; no global mode.
   auto endsWith = [&](const char* suffix) {
      const size_t n = std::strlen(suffix);
      return name.size() > n && name.compare(name.size() - n, n, suffix) == 0;
   };
   const std::string t = text;
   if ((endsWith("-dye") && t == "Typical") || (endsWith("-mode") && t == "DyeDefault") || (name == "mode" && t == "None"))
   {
      value = -1;
      return true;
   }
   if (endsWith("-mode") && t == "Global")
   {
      value = -2;
      return true;
   }
   if (const std::vector<std::string>* names = OptionNames(name))
   {
      const int i = IndexOf(*names, text);
      if (i >= 0)
      {
         value = i;
         return true;
      }
   }
   return false;
}

bool ParseScopeSpec(const std::string& text, ScopeSpec& spec, std::string& err)
{
   size_t i = 0;
   while (i < text.size())
   {
      while (i < text.size() && (text[i] == ' ' || text[i] == ',' || text[i] == ';' || text[i] == '\n' || text[i] == '\r' ||
                                 text[i] == '\t'))
         i++;
      // A text option: name="..." (\" \\ \n escaped), its value up to the closing quote.
      {
         size_t q = i;
         while (q < text.size() && text[q] != '=' && text[q] != ' ' && text[q] != ',' && text[q] != ';' && text[q] != '\n')
            q++;
         if (q + 1 < text.size() && text[q] == '=' && text[q + 1] == '"')
         {
            const std::string name = text.substr(i, q - i);
            std::string v;
            size_t k = q + 2;
            bool closed = false;
            for (; k < text.size(); ++k)
            {
               const char c = text[k];
               if (c == '\\' && k + 1 < text.size())
               {
                  const char d = text[++k];
                  v += d == 'n' ? '\n' : d;
               }
               else if (c == '"')
               {
                  closed = true;
                  break;
               }
               else
                  v += c;
            }
            if (!closed || !ScopeSpecSetText(spec, name, v))
            {
               err = !closed ? "an unclosed quote in option '" + name + "'" : "bad option '" + name + "'";
               return false;
            }
            i = k + 1;
            continue;
         }
      }
      size_t j = i;
      while (j < text.size() && text[j] != ' ' && text[j] != ',' && text[j] != ';' && text[j] != '\n') j++;
      if (j == i) break;
      const std::string tok = text.substr(i, j - i);
      const size_t eq = tok.find('=');
      double v = 0.0;
      if (eq == std::string::npos || !ScopeOptionValue(tok.substr(0, eq), tok.c_str() + eq + 1, v) ||
          !ScopeSpecSet(spec, tok.substr(0, eq), v))
      {
         err = "bad option '" + tok + "'";
         return false;
      }
      i = j;
   }
   return true;
}

void ScopeSensorDims(const ScopeSpec& spec, unsigned& w, unsigned& h)
{
   // The camera's sensor: up to 4096 x 4096 (MM Camera.SensorWidthPx / SensorHeightPx); height 0 = square. Rendered in
   // windows (strips), up to kMaxStripFovPx.
   const double cap = ScopeSpecGet(spec, "window-rows") > 0 ? kMaxStripFovPx : kMaxFovPx;
   const double size = ScopeSpecGet(spec, "size"), height = ScopeSpecGet(spec, "height");
   w = static_cast<unsigned>(std::min(cap, std::max(1.0, size)));
   h = height > 0 ? static_cast<unsigned>(std::min(cap, std::max(1.0, height))) : w;
}

void ScopeWindowRows(const ScopeSpec& spec, unsigned& y0, unsigned& rows)
{
   unsigned w = 0, h = 0;
   ScopeSensorDims(spec, w, h);
   const double r = ScopeSpecGet(spec, "window-rows");
   if (!(r > 0))
   {
      y0 = 0;
      rows = h;
      return;
   }
   y0 = static_cast<unsigned>(std::min(static_cast<double>(h - 1), std::max(0.0, std::floor(ScopeSpecGet(spec, "window-y0")))));
   rows = static_cast<unsigned>(std::min(static_cast<double>(h - y0), std::max(1.0, std::round(r))));
}

void ScopeMovieDims(const ScopeSpec& spec, unsigned& w, unsigned& h, long& frames)
{
   unsigned y0 = 0;
   ScopeSensorDims(spec, w, h);
   ScopeWindowRows(spec, y0, h);
   frames = static_cast<long>(std::min(100000.0, std::max(1.0, ScopeSpecGet(spec, "frames"))));
   if (ScopeSpecGet(spec, "prepare") >= 1)
      frames = 0;   // prepare: the world and the PSF kernel only
}

double KernelWavelengthNm(double lambdaNm)
{
   return 2 * std::floor(lambdaNm / 2 + 0.5);
}

namespace {

// The camera's noise maps and seeds for a RandomSeed (StackGenerationWorker).
struct NoiseSetup
{
   PixelOffsetMap offsetMap;
   PixelGainMap gainMap;
   PixelReadNoiseMap rnMap;
   uint32_t noiseSeed = 0;
   uint32_t pixelBase = 0;   // a window's first pixel on the sensor (ApplyNoiseChain)
   NoiseSetup(long seed, unsigned W, unsigned H, const SimulationParams& p)
   {
      std::mt19937_64 rng(static_cast<uint64_t>(seed));
      offsetMap.Generate(W, H, p.offsetAdu, p.offsetStdAdu, rng);
      gainMap.Generate(W, H, p.gainPhotonsPerAdu, p.pixelGainStdFraction, rng);
      rnMap.Generate(W, H, p.readNoiseElectrons, p.pixelReadNoiseStdFraction, rng);
      noiseSeed = static_cast<uint32_t>(static_cast<uint64_t>(seed) ^ 0x9E3779B9ULL);
   }
   // A window (window-rows): the sensor's maps' rows rowY0 .. rowY0 + H - 1, the noise drawn at the sensor's pixels.
   NoiseSetup(long seed, unsigned W, unsigned H, unsigned sensorH, unsigned rowY0, const SimulationParams& p)
   {
      std::mt19937_64 rng(static_cast<uint64_t>(seed));
      offsetMap.Generate(W, sensorH, p.offsetAdu, p.offsetStdAdu, rng, rowY0, H);
      gainMap.Generate(W, sensorH, p.gainPhotonsPerAdu, p.pixelGainStdFraction, rng, rowY0, H);
      rnMap.Generate(W, sensorH, p.readNoiseElectrons, p.pixelReadNoiseStdFraction, rng, rowY0, H);
      noiseSeed = static_cast<uint32_t>(static_cast<uint64_t>(seed) ^ 0x9E3779B9ULL);
      pixelBase = rowY0 * W;
   }
};

// A movie's camera maps: a function of the seed, the size and the camera's six numbers, so the last ones made are
// kept (2026-11-29: three maps of normals from one serial generator at every movie's start -- every live frame's).
// A window's (a strip's rows) are made each time.
std::shared_ptr<const NoiseSetup> SharedNoise(long seed, unsigned W, unsigned H, unsigned sensorH, unsigned rowY0,
                                              bool window, const SimulationParams& p)
{
   if (window)
      return std::make_shared<const NoiseSetup>(seed, W, H, sensorH, rowY0, p);
   struct Kept
   {
      std::array<double, 9> key{};
      std::shared_ptr<const NoiseSetup> maps;
   };
   static std::mutex mutex;
   static Kept kept[2];   // most recent first
   const std::array<double, 9> key = { static_cast<double>(seed), static_cast<double>(W), static_cast<double>(H),
                                       p.offsetAdu, p.offsetStdAdu, p.gainPhotonsPerAdu, p.pixelGainStdFraction,
                                       p.readNoiseElectrons, p.pixelReadNoiseStdFraction };
   {
      std::lock_guard<std::mutex> g(mutex);
      for (Kept& k : kept)
         if (k.maps && k.key == key)
            return k.maps;
   }
   auto made = std::make_shared<const NoiseSetup>(seed, W, H, p);
   std::lock_guard<std::mutex> g(mutex);
   kept[1] = std::move(kept[0]);
   kept[0] = { key, made };
   return made;
}

// The dye slots and per-structure overrides of a spec (JS dyeOverrides).
void SpecOverrides(const ScopeSpec& spec, std::vector<DyeSlot>& slots, std::vector<DyeOverrides>& byStructure)
{
   slots.assign(3, DyeSlot());
   for (int n = 0; n < 3; ++n)
   {
      const std::string k = "dye" + std::to_string(n + 1) + ".source";
      slots[static_cast<size_t>(n)].source = static_cast<int>(ScopeSpecGet(spec, k.c_str()));
   }
   byStructure.assign(ISC_STRUCT_COUNT, DyeOverrides());
   for (const auto& kv : spec)
   {
      OverrideKey ok;
      if (!ParseOverrideKey(kv.first, ok) || ok.field == "source")
         continue;
      if (ok.slot >= 0)
         slots[static_cast<size_t>(ok.slot)].overrides[ok.field] = kv.second;
      else if (ok.structure >= 0)
         byStructure[static_cast<size_t>(ok.structure)][ok.field] = kv.second;
   }
}

std::string Opt(const char* prefix, const char* name)
{
   return std::string(prefix) + "-" + name;
}

} // namespace

// A structure's dye choice and mode request as the spec gives them, resolved (JS structureDyeChoice): <prefix>-mode
// -2 = the global mode option (-1 there: none); <prefix>-dye -1 = the target's typical dye in that mode (the library's
// default mode when none is asked).
static void StructureDyeChoice(const ScopeSpec& spec, int s, int& choice, int& mode)
{
   auto O = [&](const std::string& n) { return ScopeSpecGet(spec, n.c_str()); };
   const char* P = StructurePrefix(s);
   mode = static_cast<int>(O(Opt(P, "mode")));
   if (mode == -2)
      mode = static_cast<int>(O("mode"));
   if (mode < -1)
      mode = -1;
   choice = static_cast<int>(O(Opt(P, "dye")));
   if (choice == DyeNoneChoice())
      choice = -1;   // no label: resolved as Typical for the callers that ask; ScopeTargetOn is false
   if (choice == -1)
   {
      if (mode < 0)
         mode = DefaultDyeMode();
      choice = TargetAt(s).typicalDye[mode];
   }
}

bool ScopeStructureDye(const ScopeSpec& spec, int s, EffectiveDye& eff, int& choice, std::string& err)
{
   if (s < 0 || s >= ISC_STRUCT_COUNT)
   {
      err = "structure " + std::to_string(s) + " out of range";
      return false;
   }
   std::vector<DyeSlot> slots;
   std::vector<DyeOverrides> byStructure;
   SpecOverrides(spec, slots, byStructure);
   int mode = -1;
   StructureDyeChoice(spec, s, choice, mode);
   return MakeEffectiveDye(choice, slots, byStructure[static_cast<size_t>(s)], mode, eff, err);
}

double ScopeStructureLabelingPct(const ScopeSpec& spec, int s, int mode)
{
   const double pct = ScopeSpecGet(spec, Opt(StructurePrefix(s), "label-pct").c_str());
   return pct >= 0 ? pct : TargetAt(s).typicalPct[mode];
}

bool ScopeTargetOn(const ScopeSpec& spec, int s)
{
   const std::vector<int> mounted = ScopeMountedStructures(spec);
   if (std::find(mounted.begin(), mounted.end(), s) == mounted.end())
      return false;
   const char* P = StructurePrefix(s);
   if (static_cast<int>(ScopeSpecGet(spec, Opt(P, "dye").c_str())) == DyeNoneChoice() ||
       ScopeSpecGet(spec, Opt(P, "label-pct").c_str()) == 0)
      return false;
   const std::string density = Opt(P, "density");
   return !IsNamedOption(density) || ScopeSpecGet(spec, density.c_str()) > 0;
}

// The camera of a spec: the preset's values for every option the spec does
// not set (JS scopeCamera).
struct ScopeCamera
{
   std::string preset;
   int qeCurve = 0;
   double qeFlat = 0.85;
   bool emccd = false;
   double darkPerSec = 0, gainPhotonsPerAdu = 1, offsetAdu = 100, offsetStdAdu = 0, readNoiseElectrons = 0;
   double gainStdFraction = 0, readNoiseStdFraction = 0, emGain = 300, cicElectrons = 0, bitDepth = 16;
};

void ScopeLights(const ScopeSpec& spec, bool& epi, bool& trans)
{
   const double e = ScopeSpecGet(spec, "light-epi"), t = ScopeSpecGet(spec, "light-trans");
   const bool brightField = ScopeSpecGet(spec, "modality") == 1;
   epi = e >= 0 ? e != 0 : !brightField;
   trans = t >= 0 ? t != 0 : brightField;
}

// The preset's gain depends on the imaging (CameraPresetGain): the lamp on
// (BrightField, alone or with fluorescence), or every structure in WideField
// mode (JS wideFieldOrBrightField).
static bool WideFieldOrBrightField(const ScopeSpec& spec, bool& out, std::string& err)
{
   bool epi = false;
   ScopeLights(spec, epi, out);
   if (out)
      return true;
   out = true;
   int on = 0;
   for (int s : ScopeMountedStructures(spec))
   {
      if (!ScopeTargetOn(spec, s))
         continue;
      EffectiveDye eff;
      int choice = 0;
      if (!ScopeStructureDye(spec, s, eff, choice, err))
         return false;
      out = out && DyeModeNames()[static_cast<size_t>(eff.mode)] == "WideField";
      ++on;
   }
   out = out && on > 0;
   return true;
}

static bool MakeScopeCamera(const ScopeSpec& spec, ScopeCamera& c, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   const int pi = static_cast<int>(O("camera-preset"));
   if (pi < 0 || pi >= static_cast<int>(CameraIds().size()))
   {
      err = "camera preset " + std::to_string(pi) + " out of range";
      return false;
   }
   const CameraData& preset = CameraAt(pi);
   bool wide = false;
   if (!WideFieldOrBrightField(spec, wide, err))
      return false;
   auto C = [&](const char* n, CameraField f) {
      const double v = f == CAM_GAIN ? CameraPresetGain(preset, wide) : preset.v[f];
      return spec.count(n) || std::isnan(v) ? O(n) : v;
   };
   c.preset = preset.id;
   c.emccd = O("camera-type") >= 0 ? O("camera-type") == 1 : (preset.type && !std::strcmp(preset.type, "EMCCD"));
   c.qeCurve = O("qe-curve") >= 0 ? static_cast<int>(O("qe-curve")) : pi;
   c.qeFlat = C("qe", CAM_QE);
   c.darkPerSec = C("dark-per-sec", CAM_DARK);
   c.gainPhotonsPerAdu = C("gain", CAM_GAIN);
   c.offsetAdu = C("offset", CAM_OFFSET);
   c.offsetStdAdu = C("offset-std", CAM_OFFSET_STD);
   c.readNoiseElectrons = C("read-noise", CAM_READ_NOISE);
   c.gainStdFraction = C("gain-std-pct", CAM_GAIN_STD_PCT) / 100.0;
   c.readNoiseStdFraction = C("read-noise-std-pct", CAM_READ_NOISE_STD_PCT) / 100.0;
   c.emGain = O("em-gain") > 0 ? O("em-gain") : EmGainFromGain(CameraPreamp(preset), c.gainPhotonsPerAdu);
   c.cicElectrons = C("cic", CAM_CIC);
   c.bitDepth = C("bit-depth", CAM_BIT_DEPTH);
   return true;
}

// A resolved light preset: a library preset, or the auto preset's combination of several.
struct ResolvedLightPreset
{
   std::string id, excitationFilter, dichroic, emissionFilter;
   std::vector<double> lasers;   // per LaserLines(), kW/cm^2
   double bfpPosition;           // the BFP position it sets (NaN: none)
   explicit ResolvedLightPreset(const LightPresetData& q)
      : id(q.id), excitationFilter(q.excitationFilter ? q.excitationFilter : "None"), dichroic(q.dichroic),
        emissionFilter(q.emissionFilter), lasers(q.lasers, q.lasers + LaserLines().size()), bfpPosition(q.bfpPosition)
   {
   }
};

// The light preset of target s's dye in its mode.
static const LightPresetData* TargetLightPreset(const ScopeSpec& spec, int s, std::string& err)
{
   EffectiveDye eff;
   int choice = 0;
   if (!ScopeStructureDye(spec, s, eff, choice, err))
      return nullptr;
   const char* id = eff.dye.modes[eff.mode].lightPreset;
   const LightPresetData* q = FindLightPreset(id ? id : "");
   if (!q)
      err = std::string("no light preset '") + (id ? id : "") + "' for " + eff.dye.id;
   return q;
}

// The auto light preset (JS autoLightPreset): the presets of the labelled targets' dyes in their modes, in target
// order. One distinct preset: it. Several: each laser line at its highest power over them; their excitation filter,
// dichroic and emission filter where all agree, else no clean-up filter and the multi-band set (light_path.json
// multiTarget). No labelled target: the first mounted target's preset (a dark sample, the light as if it were labelled).
static bool AutoLightPreset(const ScopeSpec& spec, std::vector<ResolvedLightPreset>& out, std::string& err)
{
   std::vector<const LightPresetData*> qs;
   for (int s = 0; s < ISC_STRUCT_COUNT; ++s)
   {
      if (!ScopeTargetOn(spec, s))
         continue;
      const LightPresetData* q = TargetLightPreset(spec, s, err);
      if (!q)
         return false;
      if (std::find(qs.begin(), qs.end(), q) == qs.end())
         qs.push_back(q);
   }
   if (qs.empty())
   {
      // None labelled: the specimen's (the bead sample: data/specimens.json lightPreset; the slide: its dye's,
      // SlideLightPresetId), else its first target's.
      const std::vector<int> mounted = ScopeMountedStructures(spec);
      const int sp = ScopeSpecimen(spec);
      const std::string slide = sp == ISC_SPECIMEN_SLIDE ? SlideLightPresetId(static_cast<int>(ScopeSpecGet(spec, "slide-dye"))) : "";
      const char* own = !slide.empty() ? slide.c_str()
                        : sp >= 0 && sp < static_cast<int>(SpecimenIds().size()) ? SpecimenAt(sp).lightPreset : nullptr;
      const LightPresetData* q = own ? FindLightPreset(own) : !mounted.empty() ? TargetLightPreset(spec, mounted[0], err) : nullptr;
      if (!q)
      {
         if (err.empty())
            err = std::string("auto light preset: no labelled target and no light preset '") + (own ? own : "") + "'";
         return false;
      }
      qs.push_back(q);
   }
   ResolvedLightPreset r(*qs[0]);
   if (qs.size() > 1)
   {
      auto same = [&](const char* LightPresetData::*f) {
         for (const LightPresetData* q : qs)
            if (std::strcmp(q->*f ? q->*f : "None", qs[0]->*f ? qs[0]->*f : "None"))
               return false;
         return true;
      };
      const bool filtersAgree = same(&LightPresetData::dichroic) && same(&LightPresetData::emissionFilter);
      for (size_t k = 1; k < qs.size(); ++k)
      {
         r.id += "+" + std::string(qs[k]->id);
         // The BFP position where all agree (NaN = none; JS autoLightPreset), else none (epi).
         const double b = qs[k]->bfpPosition;
         if (!(b == r.bfpPosition || (std::isnan(b) && std::isnan(r.bfpPosition))))
            r.bfpPosition = std::numeric_limits<double>::quiet_NaN();
         for (size_t l = 0; l < r.lasers.size(); ++l)
            r.lasers[l] = std::max(r.lasers[l], qs[k]->lasers[l]);
      }
      if (!(filtersAgree && same(&LightPresetData::excitationFilter)))
         r.excitationFilter = "None";
      if (!filtersAgree)
      {
         r.dichroic = MultiTargetDichroic();
         r.emissionFilter = MultiTargetEmissionFilter();
      }
   }
   out.assign(1, r);
   return true;
}

bool ScopeAutoLightPreset(const ScopeSpec& spec, ScopeLightPresetValues& out, std::string& err)
{
   std::vector<ResolvedLightPreset> r;
   if (!AutoLightPreset(spec, r, err))
      return false;
   out.id = r[0].id;
   out.excitationFilter = r[0].excitationFilter;
   out.dichroic = r[0].dichroic;
   out.emissionFilter = r[0].emissionFilter;
   out.lasers = r[0].lasers;
   out.bfpPosition = ScopePresetBfpPosition(spec, r[0].bfpPosition);
   return true;
}

const char* ScopeTargetRow(int s) { return TextOf(TargetAt(s)).row; }

// The light preset a spec asks for (JS scopeLightPreset): none (out empty), a library preset, or the auto one.
static bool ScopeLightPreset(const ScopeSpec& spec, std::vector<ResolvedLightPreset>& out, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   out.clear();
   const int i = static_cast<int>(O("light-preset"));
   if (i < 0)
      return true;
   if (i == 0)
      return AutoLightPreset(spec, out, err);
   const LightPresetData* q =
      i - 1 < static_cast<int>(LightPresetIds().size()) ? FindLightPreset(LightPresetIds()[static_cast<size_t>(i - 1)]) : nullptr;
   if (!q)
   {
      err = "light preset " + std::to_string(i) + " out of range";
      return false;
   }
   out.assign(1, ResolvedLightPreset(*q));
   return true;
}

// The light path of a spec (JS scopeLightPath): the light preset's values for
// the options the spec does not give.
static bool MakeScopeLightPath(const ScopeSpec& specIn, const ScopeCamera& camera, LightPath& lp, std::string& err)
{
   std::vector<ResolvedLightPreset> preset;
   if (!ScopeLightPreset(specIn, preset, err))
      return false;
   ScopeSpec spec = specIn;
   const std::vector<int>& lines = LaserLines();
   if (!preset.empty())
   {
      const ResolvedLightPreset& q = preset[0];
      for (size_t l = 0; l < lines.size(); ++l)
      {
         const std::string k = "laser-" + std::to_string(lines[l]);
         if (!spec.count(k))
            spec[k] = q.lasers[l];
      }
      if (!spec.count("ex-filter"))
         spec["ex-filter"] = IndexOf(ExcitationFilterIds(), q.excitationFilter);
      if (!spec.count("dichroic"))
         spec["dichroic"] = IndexOf(DichroicIds(), q.dichroic);
      if (!spec.count("em-filter"))
         spec["em-filter"] = IndexOf(EmissionFilterIds(), q.emissionFilter);
   }
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   LightPathSettings s;
   for (int nm : lines)
      s.lasers.push_back({ static_cast<double>(nm), std::max(0.0, O(("laser-" + std::to_string(nm)).c_str())) });
   if (O("laser-custom-nm") > 0)
      s.lasers.push_back({ O("laser-custom-nm"), std::max(0.0, O("laser-custom")) });
   s.excitationFilter = static_cast<int>(O("ex-filter"));
   s.exLoNm = O("ex-lo-nm");
   s.exHiNm = O("ex-hi-nm");
   s.dichroic = static_cast<int>(O("dichroic"));
   s.dichroicEdgeNm = O("dichroic-edge-nm");
   s.emissionFilter = static_cast<int>(O("em-filter"));
   s.emLoNm = O("em-lo-nm");
   s.emHiNm = O("em-hi-nm");
   s.qeCurve = camera.qeCurve;
   s.qeFlat = camera.qeFlat;
   s.na = O("na");
   s.immersionIndex = O("immersion-index");
   s.chamberHeightUm = std::max(0.0, O("chamber-height-um"));
   return MakeLightPath(s, lp, err);
}

// The test specimen's chrome (spec/ALGORITHM.md "Test specimen"): the TetraSpeck components of the slide's Mix as
// equivalent dyes on its surface, sigma_c per um^2 each, chosen so that a large in-focus chrome area reaches the
// camera's full scale at kTtSaturationKWcm2 under each of the Slide-405/488/561/640 presets (their filters, that
// line alone) with the default camera, exposure and pixel: four presets, four components, least squares with no
// negative density (the user's choice, 2026-11-30: saturate at about 1.1 kW/cm^2). Solved once.
constexpr double kTtSaturationKWcm2 = 1.1;
constexpr double kTtEquivalentDyesPerUm2 = 1e4;   // core testtarget.h TT_DYES_PER_UM2
constexpr double kTtOneDyePerUm3MicroM = 1.0 / (6.02214076e23 * 1e-6 * 1e-15);

static bool TtMixRates(const LightPath& lp, std::vector<SlideComponent>& comps, std::string& err)
{
   SlideOptions so;   // Mix at one molecule per um^3, 1 um pixels: perPxUmSec = detected photons per dye per second
   so.dye = 0;
   so.thicknessUm = 1;
   so.concMicroM = kTtOneDyePerUm3MicroM;
   so.halfSec = 0;
   return SlidePhotophysics(so, lp, 1.0, comps, err);
}

static bool TestTargetDensities(std::map<std::string, double>& sigma, std::string& err)
{
   static std::once_flag once;
   static std::map<std::string, double> s_sigma;
   static std::string s_err;
   std::call_once(once, [] {
      const ScopeSpec base;
      auto O = [&](const char* n) { return ScopeSpecGet(base, n); };
      ScopeCamera cam;
      if (!MakeScopeCamera(base, cam, s_err))
         return;
      const double expSec = O("exposure-ms") / 1000.0, pxUm = O("pixel-nm") / 1000.0;
      const double fullAdu = std::pow(2.0, cam.bitDepth > 0 ? cam.bitDepth : 16.0) - 1.0;
      const double satPhotons = std::max(1.0, fullAdu - cam.offsetAdu) * cam.gainPhotonsPerAdu;
      const char* presets[4] = { "Slide-405", "Slide-488", "Slide-561", "Slide-640" };
      std::vector<std::string> ids;
      std::vector<std::map<std::string, double>> det(4);
      for (int pi = 0; pi < 4; ++pi)
      {
         const LightPresetData* q = FindLightPreset(presets[pi]);
         if (!q)
         {
            s_err = std::string("test specimen: no light preset ") + presets[pi];
            return;
         }
         ScopeSpec r = base;
         const std::vector<int>& lines = LaserLines();
         for (size_t l = 0; l < lines.size(); ++l)
            r["laser-" + std::to_string(lines[l])] = q->lasers[l] > 0 ? kTtSaturationKWcm2 : 0.0;
         r["ex-filter"] = IndexOf(ExcitationFilterIds(), q->excitationFilter ? q->excitationFilter : "None");
         r["dichroic"] = IndexOf(DichroicIds(), q->dichroic);
         r["em-filter"] = IndexOf(EmissionFilterIds(), q->emissionFilter);
         LightPath lp;
         if (!MakeScopeLightPath(r, cam, lp, s_err))
            return;
         std::vector<SlideComponent> comps;
         if (!TtMixRates(lp, comps, s_err))
            return;
         for (const SlideComponent& c : comps)
         {
            det[static_cast<size_t>(pi)][c.id] = c.perPxUmSec;
            if (std::find(ids.begin(), ids.end(), c.id) == ids.end())
               ids.push_back(c.id);
         }
      }
      // Least squares over the presets ((A^T A) y = A^T b, A[p][c] = pixel area x exposure x the detected rate), a
      // component that comes out negative set to 0 and the rest solved again.
      const size_t nc = ids.size();
      std::vector<bool> on(nc, true);
      std::vector<double> x(nc, 0.0);
      for (size_t round = 0; round <= nc; ++round)
      {
         std::vector<size_t> col;
         for (size_t c = 0; c < nc; ++c)
            if (on[c])
               col.push_back(c);
         const size_t m = col.size();
         std::vector<double> A(m * m, 0.0), b(m, 0.0);
         for (int pi = 0; pi < 4; ++pi)
         {
            std::vector<double> row(m);
            for (size_t j = 0; j < m; ++j)
            {
               auto it = det[static_cast<size_t>(pi)].find(ids[col[j]]);
               row[j] = it == det[static_cast<size_t>(pi)].end() ? 0.0 : it->second * pxUm * pxUm * expSec;
            }
            for (size_t i = 0; i < m; ++i)
            {
               b[i] += row[i] * satPhotons;
               for (size_t j = 0; j < m; ++j)
                  A[i * m + j] += row[i] * row[j];
            }
         }
         for (size_t k = 0; k < m; ++k)
         {
            size_t piv = k;
            for (size_t i = k + 1; i < m; ++i)
               if (std::fabs(A[i * m + k]) > std::fabs(A[piv * m + k]))
                  piv = i;
            for (size_t j = 0; j < m; ++j)
               std::swap(A[k * m + j], A[piv * m + j]);
            std::swap(b[k], b[piv]);
            if (!(std::fabs(A[k * m + k]) > 0))
               continue;
            for (size_t i = k + 1; i < m; ++i)
            {
               const double f = A[i * m + k] / A[k * m + k];
               for (size_t j = k; j < m; ++j)
                  A[i * m + j] -= f * A[k * m + j];
               b[i] -= f * b[k];
            }
         }
         std::vector<double> y(m, 0.0);
         for (size_t k = m; k-- > 0;)
         {
            double v = b[k];
            for (size_t j = k + 1; j < m; ++j)
               v -= A[k * m + j] * y[j];
            y[k] = std::fabs(A[k * m + k]) > 0 ? v / A[k * m + k] : 0.0;
         }
         bool neg = false;
         std::fill(x.begin(), x.end(), 0.0);
         for (size_t j = 0; j < m; ++j)
         {
            x[col[j]] = y[j];
            if (y[j] < 0)
            {
               on[col[j]] = false;
               neg = true;
            }
         }
         if (!neg)
            break;
      }
      for (size_t c = 0; c < nc; ++c)
         s_sigma[ids[c]] = std::max(0.0, x[c]);
   });
   if (!s_err.empty())
   {
      err = s_err;
      return false;
   }
   sigma = s_sigma;
   return true;
}

// The chrome's components under lp: perPxUmSec = detected photons per equivalent dye (the core's
// ISC_DENSITY_TT_CHROME unit, kTtEquivalentDyesPerUm2 per um^2) per second. The chrome does not bleach.
static bool TestTargetPhotophysics(const LightPath& lp, std::vector<SlideComponent>& out, std::string& err)
{
   out.clear();
   std::map<std::string, double> sigma;
   if (!TestTargetDensities(sigma, err))
      return false;
   std::vector<SlideComponent> comps;
   if (!TtMixRates(lp, comps, err))
      return false;
   for (SlideComponent& c : comps)
   {
      auto it = sigma.find(c.id);
      const double sg = it == sigma.end() ? 0.0 : it->second;
      if (!(sg > 0))
         continue;
      c.perPxUmSec *= sg / kTtEquivalentDyesPerUm2;
      c.bleachPerSec = 0;
      out.push_back(c);
   }
   return true;
}

std::vector<std::pair<std::string, double>> ScopeTestTargetDensities()
{
   std::map<std::string, double> sigma;
   std::string err;
   std::vector<std::pair<std::string, double>> out;
   if (TestTargetDensities(sigma, err))
      for (const auto& kv : sigma)
         out.push_back(kv);
   return out;
}

double ScopeBfpPosition(const ScopeSpec& spec)
{
   auto it = spec.find("illum-bfp");
   if (it != spec.end())
      return std::max(0.0, it->second);
   std::vector<ResolvedLightPreset> q;
   std::string err;
   if (!ScopeLightPreset(spec, q, err) || q.empty())
      return 0.0;
   return ScopePresetBfpPosition(spec, q[0].bfpPosition);
}

double ScopePresetBfpPosition(const ScopeSpec& spec, double presetBfp)
{
   if (std::isnan(presetBfp))
      return 0.0;
   const int sp = ScopeSpecimen(spec);
   const double own = sp >= 0 && sp < static_cast<int>(SpecimenIds().size()) ? SpecimenAt(sp).bfpPosition
                                                                             : std::numeric_limits<double>::quiet_NaN();
   return std::max(0.0, !std::isnan(own) ? own : presetBfp);
}

BeamSet ScopeBeamSet(const ScopeSpec& spec)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   const int type = std::max(0, std::min(static_cast<int>(SimTypeNames().size()) - 1, static_cast<int>(O("sim-type"))));
   const int pol = std::max(0, std::min(static_cast<int>(SimPolarizationNames().size()) - 1,
                                        static_cast<int>(O("sim-polarization"))));
   // The matrix's rows: beam j's columns given.
   std::map<int, std::vector<std::pair<int, double>>> rows;
   for (const auto& kv : spec)
   {
      int c = -1;
      const int j = BeamKeyIndex(kv.first, &c);
      if (j >= 0)
         rows[j].push_back({ c, kv.second });
   }
   if ((type == SIM_OFF && rows.empty()) || SimTypeIsMaps(type) || SimTypeIsScan(type))
      return BeamSet();   // the legacy single beam (Excitation::Make's old path); the BFP light maps carry no beams
   BeamSet set = MakeBeams(type, ScopeBfpPosition(spec), pol, O("sim-centre-amp"));
   if (O("sim-phases") > 0)
      set.phases = static_cast<int>(O("sim-phases"));
   if (O("sim-angles") > 0)
      set.angles = static_cast<int>(O("sim-angles"));
   set.order = O("sim-order") != 0 ? SIM_ORDER_PHASE_MAJOR : SIM_ORDER_ANGLE_MAJOR;
   set.angle0Deg = O("sim-angle0-deg");
   set.phase0 = O("sim-phase0");
   set.driftTurnsPerSqrtSec = std::max(0.0, O("sim-phase-drift-turns-per-sqrt-sec"));
   set.driftTurnsPerSec = O("sim-phase-drift-turns-per-sec");
   for (const auto& r : rows)
      ApplyBeamRow(set, r.first, r.second);
   // The phase matrix: the entries given over the program's differences, within its states x the opposing pairs.
   const std::vector<std::pair<int, int>> pairs = OpposingPairs(set);
   const int np = static_cast<int>(pairs.size());
   std::vector<double> given;
   for (const auto& kv : spec)
   {
      int k = -1;
      const int s = PhaseKeyIndex(kv.first, &k);
      if (s < 0 || s >= set.Period() || k >= np)
         continue;
      if (given.empty())
         for (int i = 0; i < set.Period() * np; ++i)
            given.push_back(PairPhaseDeg(set, pairs, i / np, i % np));
      given[static_cast<size_t>(s * np + k)] = kv.second;
   }
   set.pairPhaseDeg = std::move(given);
   return set;
}

// The beam set's key for the light that the kinetics run on (the cycle mean): what changes the components -- the
// beams, their polarization, the angles -- not the phases, the order or the drift.
std::string ScopeBeamMeanKey(const ExcitationSpec& e)
{
   if (e.maps)
   {
      char b[64];
      std::snprintf(b, sizeof b, ";maps%016llx", static_cast<unsigned long long>(e.maps->Hash()));
      return b;
   }
   if (e.beams.beams.empty())
      return std::string();
   char b[96];
   std::snprintf(b, sizeof b, ";beams[pol%d;a%d;a0%.10g;f%.10g;l%.10g]", e.beams.polarization, e.beams.angles,
                 e.beams.angle0Deg, e.fObjUm, e.lambdaRefNm);
   return std::string(b) + FormatBeamMatrix(e.beams.beams);
}

// The beam set's numbers for a numeric cache key (BgMapCache: the background and slide maps are the mean light's, which
// a beam set changes; 2026-10-31: an Off movie after a SIM2D movie in one process took the pair's map).
void AppendBeamKey(std::vector<double>& key, const ExcitationSpec& e)
{
   if (e.maps)
   {
      // The maps' content hash in two exact halves (a double holds 32 bits exactly).
      key.push_back(-1.0);
      key.push_back(static_cast<double>(e.maps->Hash() >> 32));
      key.push_back(static_cast<double>(e.maps->Hash() & 0xffffffffull));
      key.push_back(e.pivotUm);
   }
   key.push_back(static_cast<double>(e.beams.beams.size()));
   if (e.beams.beams.empty())
      return;
   key.push_back(static_cast<double>(e.beams.polarization));
   key.push_back(static_cast<double>(e.beams.angles));
   key.push_back(e.beams.angle0Deg);
   key.push_back(e.fObjUm);
   key.push_back(e.lambdaRefNm);
   for (const Beam& b : e.beams.beams)
      for (int c = 0; c < kBeamColumns; ++c)
         key.push_back(BeamColumn(b, c));
}

ExcitationSpec ScopeExcitationSpec(const ScopeSpec& spec)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   unsigned W = 0, H = 0;
   ScopeSensorDims(spec, W, H);   // (a window: the beam is the sensor's)
   ExcitationSpec e;
   e.profile = static_cast<int>(O("illum-profile"));
   e.fwhmPct = std::min(300.0, std::max(10.0, O("illum-fwhm")));
   // illum-fwhm is a share of the FOV's longer side (the width of a square FOV, as before).
   e.fovSpanUm = std::max(W, H) * O("pixel-nm") / 1000.0;
   e.bfp = ScopeBfpPosition(spec);
   e.na = O("na");
   e.nImm = O("immersion-index");
   e.nMed = O("bf-n-medium");
   e.pivotUm = O("focus-um") + O("z");
   e.beams = ScopeBeamSet(spec);
   e.anchorFocus = O("sim-anchor") == 0;
   const int simType = static_cast<int>(O("sim-type"));
   const bool maps = SimTypeIsMaps(simType), scan = SimTypeIsScan(simType);
   if (!e.beams.beams.empty() || maps || scan)
   {
      // A beam set: the pupil's geometry, the lines the pattern is made for (the strongest at the sample sets the
      // envelope widths of a spot size), the phase drift's seed and frame time, the first frame.
      e.fObjUm = std::max(1.0, O("tube-length-mm")) * 1000.0 / std::max(1.0, O("magnification"));
      for (int nm : LaserLines())
         e.lineNm.push_back(nm);
      if (O("laser-custom-nm") > 0)
         e.lineNm.push_back(O("laser-custom-nm"));
      std::vector<LaserLine> lines;
      std::string err;
      double best = -1.0;
      e.lambdaRefNm = 640;
      if (ScopeSampleLines(spec, lines, err))
         for (const LaserLine& l : lines)
            if (l.kWPerCm2 > best)
            {
               best = l.kWPerCm2;
               e.lambdaRefNm = l.nm;
            }
      e.seed = static_cast<uint32_t>(static_cast<long>(O("seed")));
      e.expSec = std::max(1e-6, O("exposure-ms") / 1000.0);
      e.frame = static_cast<long long>(O("frame0"));
      if (maps)
      {
         // The BFP light maps (BfpField.h): the equations (bfp-maps; empty: the type's own), the lit lines.
         BfpLightParams p;
         p.text = ScopeSpecGetText(spec, "bfp-maps");
         if (p.text.find_first_not_of(" \t\r\n;") == std::string::npos)
            p.text = BfpTypeEquations(simType);
         for (const LaserLine& l : lines)
            if (l.kWPerCm2 > 0)
               p.lines.push_back(l.nm);
         p.lambdaRefNm = e.lambdaRefNm;
         p.na = e.na;
         p.nS = e.nMed;
         p.nI = e.nImm;
         p.fObjUm = e.fObjUm;
         p.bfp = e.bfp;
         p.envFwhmUm = e.fwhmPct / 100.0 * e.fovSpanUm;
         p.profile = e.profile;
         p.fovSpanUm = e.fovSpanUm;
         p.pivotUm = e.pivotUm;
         p.anchorFocus = e.anchorFocus;
         p.sheetTUm = std::max(0.05, O("sheet-thickness-um"));
         p.sheetWUm = O("sheet-width-um") > 0 ? O("sheet-width-um") : p.envFwhmUm;
         p.slots = O("bfp-slots") > 0 ? static_cast<int>(O("bfp-slots")) : BfpTypeSlots(simType);
         p.cycleFrames = std::max(0, static_cast<int>(O("bfp-cycle-frames")));
         p.zSampleUm = std::max(1.0, O("bfp-z-sample-um"));
         p.samplesPerPeriod = std::max(2.0, O("bfp-samples-per-period"));
         e.maps = BfpLight::Make(p, e.mapsError);
      }
      if (scan)
      {
         // CSLM (ScanSpot.h): the scanned spot's light, made analytically.
         ScanLightParams p;
         for (const LaserLine& l : lines)
            if (l.kWPerCm2 > 0)
               p.lines.push_back(l.nm);
         p.lambdaRefNm = e.lambdaRefNm;
         p.na = e.na;
         p.nS = e.nMed;
         p.fieldUm = O("cslm-fov-um") > 0 ? O("cslm-fov-um") : e.fovSpanUm;
         p.pixelUm = std::max(1.0, O("cslm-pixel-nm")) / 1000.0;
         p.dwellSec = std::max(1e-3, O("cslm-dwell-us")) * 1e-6;
         p.flybackSec = std::max(0.0, O("cslm-flyback-us")) * 1e-6;
         p.fill = std::min(1.0, std::max(0.01, O("cslm-fill")));
         p.zSampleUm = std::max(1.0, O("bfp-z-sample-um"));
         e.maps = MakeScanLight(p, e.mapsError);
      }
   }
   return e;
}

// An off target (ScopeTargetOn false; JS offLabel): no dyes (density 0; the label is dyes.js makeLabel({ density: 0,
// mode })), no emitting state (no PSF group, no population), no imager background.
static LabelPhysics OffLabel(const EffectiveDye& eff)
{
   LabelPhysics L;
   L.eff = eff;
   L.mode = eff.mode;
   L.off = true;
   L.label.assign(ISC_LABEL_COUNT, 0.0);
   L.label[ISC_LABEL_FLUORESCENT_FRACTION] = 1.0;
   L.label[ISC_LABEL_MODE] = eff.mode;
   L.label[ISC_LABEL_ACTIVATION_RATE] = 0.01;   // dyes.js DEFAULT_KINETICS
   L.label[ISC_LABEL_ON_SEC] = 0.05;
   L.label[ISC_LABEL_OFF_SEC] = 1.0;
   L.label[ISC_LABEL_BLEACH_PROB] = 1.0;
   L.label[ISC_LABEL_PHOTON_CV] = 0.5;
   L.label[ISC_LABEL_ORIENT_POLAR_DEG] = 90;
   for (int i = ISC_LABEL_BINDER_NM; i <= ISC_LABEL_LINKER_MAX_NM; ++i)
      L.label[static_cast<size_t>(i)] = std::numeric_limits<double>::quiet_NaN();
   return L;
}

// A target's label linkage (JS scopeLinkage): its <prefix>-binder preset (Legacy: the structure's built-in numbers),
// then each of -binder-nm, -binder-flex-nm, -linker-min-nm, -linker-max-nm that is >= 0; false for a target with no
// linkage model (the docking strands).
static bool ScopeLinkage(const ScopeSpec& spec, int s, double nm[4], std::string& err)
{
   const TargetData& t = TargetAt(s);
   if (t.linkageDefault < 0)
      return false;
   const char* P = t.prefix;
   const int i = static_cast<int>(ScopeSpecGet(spec, Opt(P, "binder").c_str()));
   if (i < 0 || i >= static_cast<int>(LinkagePresetIds().size()))
   {
      err = Opt(P, "binder") + ": no linkage preset " + std::to_string(i);
      return false;
   }
   const LinkagePresetData& q = LinkagePresetAt(i);
   if (q.structureDefault)
      LegacyLinkageNm(t.id, nm);
   else
      std::copy(q.nm, q.nm + 4, nm);
   const char* const opts[4] = { "binder-nm", "binder-flex-nm", "linker-min-nm", "linker-max-nm" };
   for (int k = 0; k < 4; ++k)
   {
      const double v = ScopeSpecGet(spec, Opt(P, opts[k]).c_str());
      if (v >= 0)
         nm[k] = v;
   }
   return true;
}

// Per structure: its effective dye, mode, world label and photophysics (JS scopeLabels).
static bool MakeScopeLabels(const ScopeSpec& spec, const LightPath& lp, std::vector<LabelPhysics>& labels,
                            std::string& err)
{
   auto O = [&](const std::string& n) { return ScopeSpecGet(spec, n.c_str()); };
   labels.assign(ISC_STRUCT_COUNT, LabelPhysics());
   for (int s = 0; s < ISC_STRUCT_COUNT; ++s)
   {
      const char* P = StructurePrefix(s);
      EffectiveDye eff;
      int choice = 0;
      if (!ScopeStructureDye(spec, s, eff, choice, err))
         return false;
      if (!ScopeTargetOn(spec, s))
      {
         labels[static_cast<size_t>(s)] = OffLabel(eff);
         continue;
      }
      const double pct = ScopeStructureLabelingPct(spec, s, eff.mode);
      LabelPhysicsOptions o;
      o.density = std::min(1.0, std::max(0.0, pct / 100));
      o.imagerNm = O(Opt(P, "imager-nm"));
      o.paintKonPerMPerSec = O(Opt(P, "paint-kon"));
      o.paintOnSec = O(Opt(P, "paint-on-sec"));
      o.darkImager = s == ISC_STRUCT_TT_SITES;   // the test specimen: no imager background (the user's choice)
      o.orientationMode = static_cast<int>(O(Opt(P, "orient")));
      o.polarDeg = O(Opt(P, "orient-polar-deg"));
      o.azimuthDeg = O(Opt(P, "orient-azimuth-deg"));
      o.wobbleDeg = O(Opt(P, "wobble-deg"));
      o.motion = static_cast<int>(O(Opt(P, "motion")));
      if (TargetAt(s).linkageDefault >= 0)
      {
         if (!ScopeLinkage(spec, s, o.linkageNm, err))
            return false;
         o.hasLinkage = true;
      }
      if (!MakeLabelPhysics(eff, lp, o, labels[static_cast<size_t>(s)], err))
         return false;
   }
   return true;
}

// The kinetic inputs of a spec (ScopeMovie.h KineticEnv): the light keys (the
// lasers, the light preset, excitation filter and dichroic, the imager
// concentrations and DNA-PAINT binding kinetics: they act from now on) and the
// dye keys (dye choices, modes, overrides).
static bool IsLightKey(const std::string& k)
{
   auto ends = [&](const char* e) {
      const size_t n = std::strlen(e);
      return k.size() >= n && k.compare(k.size() - n, n, e) == 0;
   };
   return k.compare(0, 6, "laser-") == 0 || k == "light-preset" || k == "ex-filter" || k == "ex-lo-nm" ||
          k == "ex-hi-nm" || k == "dichroic" || k == "dichroic-edge-nm" || ends("-imager-nm") || ends("-paint-kon") ||
          ends("-paint-on-sec");
}
static bool IsDyeKey(const std::string& k)
{
   auto ends = [&](const char* e) {
      const size_t n = std::strlen(e);
      return k.size() >= n && k.compare(k.size() - n, n, e) == 0;
   };
   OverrideKey ok;
   return k == "mode" || ends("-mode") || ends("-dye") || (ParseOverrideKey(k, ok) && (ok.slot >= 0 || ok.structure >= 0));
}

KineticEnv ScopeKineticEnv(const ScopeSpec& spec)
{
   KineticEnv e;
   for (const auto& kv : spec)
      if (IsLightKey(kv.first) || IsDyeKey(kv.first))
         e.insert(kv);
   return e;
}

double ScopeSampleIntensityKwCm2(const ScopeSpec& spec)
{
   ScopeCamera camera;
   LightPath lp;
   std::string err;
   if (!MakeScopeCamera(spec, camera, err) || !MakeScopeLightPath(spec, camera, lp, err))
      return 0.0;
   return LaserIntensityIn(lp, 0.0, 1e9);
}

// The spec a past epoch's rates come from: the current spec with the epoch's
// light keys, and its dye keys too when every structure's dye and mode are
// the current ones (an override change acts from then on); a dye or mode
// changed since: the current dye under the past light (spec/ALGORITHM.md).
static ScopeSpec EnvSpec(const ScopeSpec& cur, const KineticEnv& env)
{
   ScopeSpec out;
   bool sameDyes = true;
   for (int s = 0; s < ISC_STRUCT_COUNT; ++s)
   {
      int c0 = 0, m0 = 0, c1 = 0, m1 = 0;
      StructureDyeChoice(cur, s, c0, m0);
      StructureDyeChoice(env, s, c1, m1);
      sameDyes = sameDyes && c0 == c1 && m0 == m1;
   }
   for (const auto& kv : cur)
      if (!IsLightKey(kv.first) && !(sameDyes && IsDyeKey(kv.first)))
         out.insert(kv);
   for (const auto& kv : env)
      if (IsLightKey(kv.first) || sameDyes)
         out[kv.first] = kv.second;
   return out;
}

bool ScopeSampleLines(const ScopeSpec& spec, std::vector<LaserLine>& lines, std::string& err)
{
   lines.clear();
   ScopeCamera camera;
   LightPath lp;
   if (!MakeScopeCamera(spec, camera, err) || !MakeScopeLightPath(spec, camera, lp, err))
      return false;
   for (const LaserLine& l : lp.lasers)
   {
      const double I = l.kWPerCm2 * (1 - SampleAt(lp.dichroicT, l.nm));
      if (I > 0)
         lines.push_back({ l.nm, I });
   }
   return true;
}

bool ScopeEnvLabels(const ScopeSpec& cur, const KineticEnv& env, std::vector<LabelPhysics>& labels, std::string& err)
{
   const ScopeSpec es = EnvSpec(cur, env);
   ScopeCamera camera;
   LightPath lp;
   return MakeScopeCamera(es, camera, err) && MakeScopeLightPath(es, camera, lp, err) &&
          MakeScopeLabels(es, lp, labels, err);
}

struct ScopeSetup
{
   SimulationParams p;
   SampleSettings cf;
   SampleQuery q;
   unsigned W = 0, H = 0;
   // A window of the sensor (window-rows; ScopeWindowRows): H of sensorH rows from rowY0; qWhole the whole sensor's
   // query. No window: sensorH = H, rowY0 = 0, qWhole = q.
   unsigned sensorH = 0, rowY0 = 0;
   bool window = false;
   SampleQuery qWhole;
   long N = 0;
   long seed = 0;
   double expSec = 0.05, t0Sec = 0.0;
   long frame0 = 0;   // the first frame's index in the sample's frame sequence (the frame program)
   // Sample drift: the per-frame displacement (nm, zero at frame 0) and its range.
   std::vector<DriftNm> drift;
   DriftBounds driftRange;
   bool driftOn = false;
   ScopeCamera camera;
   LightPath lp;
   std::vector<LabelPhysics> labels;
   Excitation excite;   // the excitation geometry (ScopeExcitationSpec)
   // The mounted specimen's structures (ScopeMountedStructures): only their labels render; another specimen's
   // labels exist in the world but have no sites (JS S.mounted).
   std::vector<int> mounted;
   bool Mounted(int s) const { return std::find(mounted.begin(), mounted.end(), s) != mounted.end(); }
   double meanFieldDensityPerUm2 = 20, meanFieldSlabNm = 500, meanFieldMaxEmitters = 5000;
   double blinkBinnedDensityPerUm2 = 12.5, blinkBinnedMaxEmitters = 1e9;
   double blinkMeanFieldDensityPerUm2 = 1e9, blinkMeanFieldMaxEmitters = 1e9;
   int blinkBinnedUpscale = 2;
   double blinkMinPhotons = 50;
   // fresh-basis: the mean-field bleach basis made for this movie (never an earlier movie's).
   bool freshBasis = false;
   // The fiducial beads (JS S.fid): on at fid-density > 0, the type and its components through the light path.
   bool fidOn = false;
   int fidType = 0;
   std::vector<FiducialComponent> fidComps;
   // The fluorescent slide (specimen 3): its thickness and dyes through the light path (none: off).
   double slideThicknessUm = 0;
   std::vector<SlideComponent> slideComps;
   // The test specimen (specimen 4) with its target unlabelled: its chrome's TetraSpeck components (perPxUmSec: detected
   // photons per equivalent dye per second; TestTargetPhotophysics), none otherwise.
   std::vector<SlideComponent> ttComps;
};

// JS scopeSetup: frame-equivalent parameters, world settings, the FOV query,
// the camera, light path and labels.
static bool MakeScopeSetup(const ScopeSpec& spec, ScopeSetup& S, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };

   const long seed = static_cast<long>(O("seed"));
   unsigned W, H, sensorW, sensorH, rowY0, rows;
   long N;
   ScopeMovieDims(spec, W, H, N);
   ScopeSensorDims(spec, sensorW, sensorH);
   ScopeWindowRows(spec, rowY0, rows);
   const double expSec = std::max(1e-6, O("exposure-ms") / 1000.0);
   const double t0Sec = std::max(0.0, O("start-sec"));
   const int specimen = ScopeSpecimen(spec);
   if (specimen < 0 || specimen >= static_cast<int>(SpecimenIds().size()))
   {
      err = "specimen " + std::to_string(specimen) + ": not one of 0.." + std::to_string(SpecimenIds().size() - 1) +
            " (data/specimens.json)";
      return false;
   }
   S.mounted = ScopeMountedStructures(spec);
   if (!MakeScopeCamera(spec, S.camera, err) || !MakeScopeLightPath(spec, S.camera, S.lp, err) ||
       !MakeScopeLabels(spec, S.lp, S.labels, err))
      return false;
   S.excite.Make(ScopeExcitationSpec(spec));
   S.frame0 = static_cast<long>(O("frame0"));
   {
      // The fiducial beads' light (JS scopeFiducials).
      const int t = static_cast<int>(O("fid-type"));
      if (!(t >= 0 && t < static_cast<int>(FiducialTypeIds().size())))
      {
         err = "fid-type " + std::to_string(t) + ": not one of 0.." + std::to_string(FiducialTypeIds().size() - 1);
         return false;
      }
      S.fidType = t;
      S.fidOn = ScopeFiducialParams(spec)[0].second > 0;
      FiducialLightOptions fo;
      fo.dyes = O("fid-dyes");
      fo.halfSec = std::max(0.0, O("fid-bleach-half-sec"));
      fo.refKWcm2 = std::max(1e-9, O("fid-bleach-ref-kwcm2"));
      fo.blockingOD = O("fid-blocking-od");
      if (S.fidOn && !FiducialPhotophysics(t, S.lp, fo, S.fidComps, err))
         return false;
   }
   if (specimen == ISC_SPECIMEN_SLIDE)
   {
      SlideOptions so;
      so.dye = static_cast<int>(O("slide-dye"));
      so.thicknessUm = std::max(0.0, O("slide-thickness-um"));
      so.concMicroM = std::max(0.0, O("slide-conc-micromolar"));
      so.halfSec = std::max(0.0, O("slide-bleach-half-sec"));
      S.slideThicknessUm = so.thicknessUm;
      if (!SlidePhotophysics(so, S.lp, O("pixel-nm") / 1000.0, S.slideComps, err))
         return false;
      if (!(so.thicknessUm > 0) || !(so.concMicroM > 0))
         S.slideComps.clear();
   }
   if (specimen == ISC_SPECIMEN_TESTTARGET && !ScopeTargetOn(spec, ISC_STRUCT_TT_SITES) &&
       !TestTargetPhotophysics(S.lp, S.ttComps, err))
      return false;
   bool epi = false, trans = false;
   ScopeLights(spec, epi, trans);
   const bool brightField = trans && !epi;   // both: the fluorescence chain at QE 1, the lamp's photons x its QE
   const ScopeCamera& c = S.camera;

   // Fluorescence: the photon image is already in detected photons (QE(lambda)
   // in each dye's detected fraction), so the noise chain runs at QE 1; the
   // flat background takes the QE at the emission filter's centre.
   // BrightField: the QE at its lamp wavelength.
   const double bgQe = BackgroundQe(S.lp);
   SimulationParams p;
   p.pixelSizeNm = O("pixel-nm");
   p.backgroundPhotons = O("background-per-sec") * expSec * bgQe;
   p.quantumEfficiency = brightField ? SampleAt(S.lp.qe, O("bf-wavelength-nm")) : 1.0;
   p.darkCurrentElectronsPerFrame = c.darkPerSec * expSec;
   p.gainPhotonsPerAdu = c.gainPhotonsPerAdu;
   p.offsetAdu = c.offsetAdu;
   p.offsetStdAdu = c.offsetStdAdu;
   p.readNoiseElectrons = c.readNoiseElectrons;
   // The per-pixel gain and read-noise spreads are an sCMOS's (an amplifier
   // per pixel); an EMCCD reads every pixel through one (JS scopeSetup).
   p.pixelGainStdFraction = c.emccd ? 0.0 : c.gainStdFraction;
   p.pixelReadNoiseStdFraction = c.emccd ? 0.0 : c.readNoiseStdFraction;
   p.emccd = c.emccd;
   p.emGain = c.emGain;
   p.cicElectrons = c.cicElectrons;
   p.bitDepth = static_cast<int>(c.bitDepth);
   p.frameDurationSec = expSec;
   p.drift.xyNmPerSqrtSec = std::max(0.0, O("drift-xy-nm-per-sqrt-sec"));
   p.drift.zNmPerSqrtSec = std::max(0.0, O("drift-z-nm-per-sqrt-sec"));
   p.drift.xySpeedNmPerSec = std::max(0.0, O("drift-xy-speed-nm-per-sec"));
   p.drift.zSpeedNmPerSec = O("drift-z-speed-nm-per-sec");
   p.drift.xyAngleDeg = O("drift-xy-angle-deg");
   p.drift.zDirection = static_cast<int>(std::lround(O("drift-z-direction")));
   p.drift.angleWanderDeg = std::max(0.0, O("drift-xy-angle-wander-deg"));
   p.drift.zAngleWanderDeg = std::max(0.0, O("drift-z-angle-wander-deg"));
   p.drift.speedWanderPct = std::max(0.0, O("drift-speed-wander-pct"));
   p.drift.wanderTimeSec = std::max(0.0, O("drift-wander-time-sec"));

   SampleSettings cf;
   const double worldSeed = O("world-seed");
   cf.seed = worldSeed >= 0 ? static_cast<uint32_t>(static_cast<uint64_t>(worldSeed))
                            : static_cast<uint32_t>(static_cast<uint64_t>(seed) ^ 0x43454C4CULL);
   cf.cacheDir = O("disk-cache") >= 1 ? DefaultCacheDir() : std::string();
   SetPsfKernelDiskCacheDir(O("disk-cache") >= 2 ? DefaultCacheDir() : std::string());   // "" under Emscripten
   std::map<std::string, double> world = {
      { "chunkSize", O("chunk-um") }, { "density", O("occupancy") },
      { "cellDiamMin", O("cell-diam-min-um") }, { "cellDiamMax", O("cell-diam-max-um") },
      { "mtDensity", O("mt-density") }, { "npcDensity", O("npc-density") }, { "laminDensity", O("lamin-density") },
      { "enablePacking", O("packing") != 0 ? 1.0 : 0.0 },
   };
   // The specimen and its params (the origami-* options; p.<name> on top, below).
   for (const auto& kv : ScopeSpecimenParams(spec))
      world[kv.first] = kv.second;
   for (const auto& kv : ScopeFiducialParams(spec))
      world[kv.first] = kv.second;
   // p.* pass-through (known core names only), overriding the named ones.
   IscParams* probe = isc_params_new();
   for (const auto& kv : spec)
      if (kv.first.compare(0, 2, "p.") == 0 && isc_params_set(probe, kv.first.c_str() + 2, kv.second) == 0)
         world[kv.first.substr(2)] = kv.second;
   isc_params_free(probe);
   cf.params.assign(world.begin(), world.end());
   for (const LabelPhysics& l : S.labels)
      cf.labels.push_back(l.label);

   // The camera's SampleQueryFor (drift: grown below).
   const double um = p.pixelSizeNm / 1000.0, margin = 2.0;
   SampleQuery q;
   q.originXUm = O("x") - W * um / 2;
   // (a window: its first row's place on the sensor)
   q.originYUm = rowY0 > 0 ? O("y") - sensorH * um / 2 + rowY0 * um : O("y") - sensorH * um / 2;
   q.x0Um = q.originXUm - margin;
   q.x1Um = q.originXUm + W * um + margin;
   q.y0Um = q.originYUm - margin;
   q.y1Um = q.originYUm + H * um + margin;
   q.zRefUm = O("focus-um");
   q.zCullCentreUm = O("focus-um") + O("z");
   q.zHalfRangeUm = std::max(0.0, O("z-range-um")) / 2;
   q.frameSec = expSec;
   q.tSec = t0Sec;
   q.spanSec = N * expSec;
   q.frameIndex = 0;

   S.p = p;
   S.cf = cf;
   S.q = q;
   S.W = W;
   S.H = H;
   S.sensorH = sensorH;
   S.rowY0 = rowY0;
   S.window = sensorH != H;
   // The whole sensor's query (= q without a window): the beads, the regime switches' counts.
   S.qWhole = q;
   S.qWhole.originYUm = O("y") - sensorH * um / 2;
   S.qWhole.y0Um = S.qWhole.originYUm - margin;
   S.qWhole.y1Um = S.qWhole.originYUm + sensorH * um + margin;
   S.N = N;
   S.seed = seed;
   S.expSec = expSec;
   S.t0Sec = t0Sec;
   S.meanFieldDensityPerUm2 = std::max(0.0, O("mean-field-density-per-um2"));
   S.meanFieldSlabNm = std::max(0.0, O("mean-field-slab-nm"));
   S.meanFieldMaxEmitters = std::max(0.0, O("mean-field-max-emitters"));
   S.blinkBinnedDensityPerUm2 = std::max(0.0, O("blink-binned-density-per-um2"));
   S.blinkBinnedMaxEmitters = std::max(0.0, O("blink-binned-max-emitters"));
   S.blinkBinnedUpscale = std::max(1, std::min(8, static_cast<int>(std::lround(O("blink-binned-upscale")))));
   S.blinkMinPhotons = std::max(0.0, O("blink-min-photons"));
   S.freshBasis = O("fresh-basis") >= 1;
   S.blinkMeanFieldDensityPerUm2 = std::max(0.0, O("blink-mean-field-density-per-um2"));
   S.blinkMeanFieldMaxEmitters = std::max(0.0, O("blink-mean-field-max-emitters"));
   // Sample drift: the per-frame path, and the query rect grown so every
   // frame's dyes are in it (the renderer adds the drift; the dyes a frame can
   // show sit that far back) and the z window by the largest |dz| (the focus
   // itself stays: the mean-field scenes and BrightField use it).
   S.driftOn = p.drift.On();
   if (S.driftOn)
   {
      S.drift = DriftTrajectory(seed, N, expSec, p.drift);
      S.driftRange = DriftRange(S.drift);
      const DriftBounds& b = S.driftRange;
      S.q.x0Um -= b.xHi / 1000.0;
      S.q.x1Um -= b.xLo / 1000.0;
      S.q.y0Um -= b.yHi / 1000.0;
      S.q.y1Um -= b.yLo / 1000.0;
      if (S.q.zHalfRangeUm > 0.0)
         S.q.zHalfRangeUm += std::max(-b.zLo, b.zHi) / 1000.0;
      S.qWhole.x0Um = S.q.x0Um;
      S.qWhole.x1Um = S.q.x1Um;
      S.qWhole.y0Um -= b.yHi / 1000.0;
      S.qWhole.y1Um -= b.yLo / 1000.0;
      S.qWhole.zHalfRangeUm = S.q.zHalfRangeUm;
   }
   return true;
}

bool ScopeExcitation(const ScopeSpec& spec, Excitation& out, std::vector<ExcitationLine>& shares, std::string& err,
                     bool* lightKinetics)
{
   ScopeSetup S;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   out = S.excite;
   if (lightKinetics)
   {
      *lightKinetics = false;
      for (size_t s = 0; s < S.labels.size(); ++s)
         *lightKinetics = *lightKinetics || (S.Mounted(static_cast<int>(s)) && S.labels[s].mode != MODE_DNA_PAINT);
   }
   shares.clear();
   for (size_t s = 0; s < S.labels.size(); ++s)
      if (S.Mounted(static_cast<int>(s)) && S.labels[s].main.emits)
      {
         for (const StatePhysics::LineShare& l : S.labels[s].main.lineShares)
            shares.push_back({ l.nm, l.share });
         break;
      }
   return true;
}

// info.driftNm: x, y, z per frame (empty without drift).
static void DriftInfo(const ScopeSetup& S, ScopeMovieInfo& info)
{
   info.driftNm.clear();
   for (const DriftNm& d : S.drift)
   {
      info.driftNm.push_back(d.x);
      info.driftNm.push_back(d.y);
      info.driftNm.push_back(d.z);
   }
}

// The drift margin: the xy range in whole pixels plus one (um).
static double DriftMarginUm(const ScopeSetup& S)
{
   return S.driftOn ? (std::ceil(S.driftRange.MaxXyNm() / S.p.pixelSizeNm) + 1.0) * S.p.pixelSizeNm / 1000.0 : 0.0;
}

namespace {
std::mutex g_psfHookMutex;
ScopePsfHook g_psfHook;
} // namespace

void SetScopePsfRequestHook(ScopePsfHook hook)
{
   std::lock_guard<std::mutex> g(g_psfHookMutex);
   g_psfHook = std::move(hook);
}

bool ScopeLabelState(const ScopeSpec& spec, int structure, bool pre, ScopeStateReadout& out, std::string& err)
{
   ScopeSetup S;
   out = ScopeStateReadout();
   if (!MakeScopeSetup(spec, S, err))
      return false;
   if (structure < 0 || structure >= static_cast<int>(S.labels.size()))
   {
      err = "no such structure";
      return false;
   }
   const LabelPhysics& L = S.labels[static_cast<size_t>(structure)];
   const StatePhysics& st = pre ? L.pre : L.main;
   out.emits = st.emits;
   out.detectedFraction = st.detectedFraction;
   out.lambdaNm = st.lambdaNm;
   out.detectedPerSec = st.detectedPerSec;
   out.onSecNow = L.onSecNow;
   return true;
}

bool ScopeZernike(const ScopeSpec& spec, std::vector<double>& z, std::string& err)
{
   const std::vector<std::string>& presets = ZernikePresetNames();
   const int preset = static_cast<int>(ScopeSpecGet(spec, "psf-zernike-preset"));
   if (preset < 0 || preset >= static_cast<int>(presets.size()))
   {
      err = "psf-zernike-preset " + std::to_string(preset) + " out of range (0-" +
            std::to_string(presets.size() - 1) + ")";
      return false;
   }
   const ZernikeCoefficients p = ZernikePresetCoefficients(presets[static_cast<size_t>(preset)]);
   z.assign(p.begin(), p.end());
   for (const auto& kv : spec)
   {
      const int j = ZernikeKeyIndex(kv.first);
      if (j >= 0)
         z[static_cast<size_t>(j)] = kv.second;
   }
   return true;
}

bool ScopePsfRequest(const ScopeSpec& spec, double wavelengthNm, PsfGeneratorRequest& req, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   const int model = static_cast<int>(O("psf-model"));
   if (model == 0)
      return false;
   if (model == 1 || model == 2)
   {
      ScopePsfHook hook;
      {
         std::lock_guard<std::mutex> g(g_psfHookMutex);
         hook = g_psfHook;
      }
      if (hook)
      {
         if (hook(spec, wavelengthNm, req))
            return true;
         err = "psf-model " + std::to_string(model) + ": the host could not build the request";
         return false;
      }
   }
   if (model != 3)
   {
      err = "psf-model " + std::to_string(model) +
            ": only 0 (Gaussian) and 3 (GibsonLanniZernike) run here; RichardsWolf/GibsonLanni need the adapter's JVM";
      return false;
   }
   // As the camera's BuildPsfGeneratorRequest.
   req = PsfGeneratorRequest();
   req.model = PsfModelKind::GibsonLanniZernike;
   req.wavelengthNm = wavelengthNm;
   req.na = O("na");
   req.immersionIndex = O("immersion-index");
   req.pixelSizeNm = O("pixel-nm");
   req.oversampling = CappedPsfOversampling(static_cast<int>(std::min(16.0, std::max(1.0, O("psf-oversampling")))),
                                            req.pixelSizeNm, O("psf-max-sample-nm"));
   req.kernelHalfWidthPx =
      PsfKernelHalfWidthPx(std::min(20000.0, std::max(100.0, O("psf-kernel-half-width-nm"))), req.pixelSizeNm,
                           req.wavelengthNm, req.na);
   const double zStepUm = std::max(O("psf-z-step-um"), 0.001);
   req.nz = static_cast<int>(std::lround(std::max(0.0, O("psf-z-range-um")) / zStepUm)) + 1;
   req.zStepNm = zStepUm * 1000.0;
   req.sampleIndex = O("psf-sample-index");
   req.workingDistanceUm = O("psf-working-distance-um");
   req.sampleDepthNm = O("psf-sample-depth-nm");
   req.pupilSamples = static_cast<int>(std::max(0.0, O("psf-pupil-samples")));
   std::vector<double> zv;
   if (!ScopeZernike(spec, zv, err))
      return false;
   ZernikeCoefficients z{};
   std::copy(zv.begin(), zv.end(), z.begin());
   req.zernikeCoefficients = FormatZernikeCoefficients(z, ',');
   req.maskType = O("psf-mask") == 1 ? PsfMaskType::DoubleHelix : PsfMaskType::None;
   req.maskModes = static_cast<int>(std::min(8.0, std::max(2.0, O("psf-mask-modes"))));
   req.maskWaist = O("psf-mask-waist");
   req.interpMode = static_cast<PsfInterpMode>(static_cast<int>(std::min(3.0, std::max(0.0, O("psf-interp")))));
   return true;
}

// The beads' PSF request: the molecules' (ScopePsfRequest) over the beads' own z span, fid-psf-z-range-um, in a
// window of at most kFiducialKernelHalfWidthNm (the halo beyond; false with no error: the Gaussian).
static bool FiducialPsfRequest(const ScopeSpec& spec, double wavelengthNm, PsfGeneratorRequest& req, std::string& err)
{
   if (!ScopePsfRequest(spec, wavelengthNm, req, err))
      return false;
   if (req.zStepNm > 0)
      req.nz = static_cast<int>(std::lround(std::max(0.0, ScopeSpecGet(spec, "fid-psf-z-range-um")) * 1000.0 / req.zStepNm)) + 1;
   req.kernelHalfWidthPx = std::min(req.kernelHalfWidthPx, PsfKernelHalfWidthPx(kFiducialKernelHalfWidthNm, req.pixelSizeNm,
                                                                                req.wavelengthNm, req.na));
   return true;
}

bool ScopePsfKernel(const ScopeSpec& spec, double wavelengthNm, PsfKernelCache& cache, std::string& err)
{
   cache = PsfKernelCache();
   PsfGeneratorRequest req;
   err.clear();
   if (!ScopePsfRequest(spec, wavelengthNm, req, err))
      return err.empty(); // Gaussian: no kernel, not an error
   return ComputePsfKernelCache(req, cache, err);
}

// The CSLM pinhole (2026-11-29, spec/ALGORITHM.md "CSLM pinhole"): its radius in the sample, um (0: none), for light of
// wavelength lambdaNm: half of au x 1.22 lambda / NA.
double ScopePinholeRadiusUm(const ScopeSpec& spec, double lambdaNm)
{
   const double au = ScopeSpecGet(spec, "cslm-pinhole-au");
   if (!(au > 0) || !SimTypeIsScan(static_cast<int>(ScopeSpecGet(spec, "sim-type"))))
      return 0.0;
   return 0.5 * au * 1.22 * lambdaNm / 1000.0 / std::max(1e-6, ScopeSpecGet(spec, "na"));
}

double ScopeRescan(const ScopeSpec& spec)
{
   if (!(ScopePinholeRadiusUm(spec, 600) > 0))
      return 1.0;
   return std::min(5.0, std::max(0.25, ScopeSpecGet(spec, "cslm-rescan")));
}

// A kernel stack seen through the pinhole: each plane (defocus dz) x sum over the scan's lines of the line's share x
// the pass P_l(r, |dz|) (FocusedSpot::PinholePassProfile), r the sample's distance from the emitter; a plane's sum is
// then the light the pinhole passes from a dye that far from the focus (< 1). Memoised (the base's serial, the radius,
// the weights, the scan light, the re-scan).
// With a re-scan magnification M != 1 (cslm-rescan, 2026-11-29; spec/ALGORITHM.md "CSLM pinhole", re-scan): the light
// passing the pinhole at p (sample units, from the spot) reaches the camera at M s + p, s the spot's place; in the
// sample's units on the camera (the pixel size / M) a dye's image is K(u) = int_{|p| < a} h_ex(u - p / M) h_em(u +
// (1 - 1/M) p) dp (M = 1: h_em(u) P(u), the plain pinhole), made by a quadrature over the disk (rings).
PsfKernelCache PinholeKernel(const PsfKernelCache& base, const std::shared_ptr<const BfpLight>& light, double aUm,
                             const ExcitationShares& shares, double pixelNm, double rescan = 1.0)
{
   const ScanLight* sc = light ? light->Scan() : nullptr;
   if (!base.valid || !sc || !(aUm > 0) || base.Planes().empty())
      return base;
   // The lines' weights (the shares at the scan's lines; none: equal).
   std::vector<double> w(static_cast<size_t>(sc->LineCount()), 0.0);
   double tot = 0.0;
   for (int l = 0; l < sc->LineCount(); ++l)
      for (const ExcitationLine& s : shares)
         if (std::fabs(s.nm - sc->Spot(l).Nm()) < 0.5)
            w[static_cast<size_t>(l)] += s.share;
   for (double v : w)
      tot += v;
   for (double& v : w)
      v = tot > 0 ? v / tot : 1.0 / w.size();
   struct Entry
   {
      uint64_t serial = 0;
      double a = 0, pixelNm = 0;
      std::vector<double> w;
      std::shared_ptr<const BfpLight> light;
      PsfKernelCache kernel;
      double rescan = 1.0;
   };
   static std::mutex mu;
   static std::list<Entry> memo;
   {
      std::lock_guard<std::mutex> lk(mu);
      for (auto it = memo.begin(); it != memo.end(); ++it)
         if (it->serial == base.Serial() && it->a == aUm && it->pixelNm == pixelNm && it->w == w && it->light == light &&
             it->rescan == rescan)
         {
            memo.splice(memo.begin(), memo, it);
            return it->kernel;
         }
   }
   const auto tk = TimingClock::now();
   const int os = std::max(1, base.oversampling), S = base.sizeOversampled, hw = base.halfWidthOversampled;
   const double pitch = pixelNm / 1000.0 / os;   // um per oversampled sample
   const double dr = pitch / 2;
   const int nr = static_cast<int>(std::ceil(hw * std::sqrt(2.0) * pitch / dr)) + 3;
   PsfKernelPlanes d;
   d.planes = base.Planes();
   const int nz = static_cast<int>(d.planes.size());
   const double M = rescan;
   // The M = 1 pass of plane iz: P(r) on steps dr (the lines' shares).
   auto passOf = [&](int iz, std::vector<double>& P) {
      const double dz = std::fabs((iz - nz / 2) * base.zStepNm / 1000.0);
      std::vector<double> one;
      P.assign(static_cast<size_t>(nr), 0.0);
      for (int l = 0; l < sc->LineCount(); ++l)
      {
         if (!(w[static_cast<size_t>(l)] > 0))
            continue;
         sc->Spot(l).PinholePassProfile(aUm, dz, dr, nr, one);
         for (int i = 0; i < nr; ++i)
            P[static_cast<size_t>(i)] += w[static_cast<size_t>(l)] * one[static_cast<size_t>(i)];
      }
   };
   auto passAt = [&](const std::vector<double>& P, int x, int y) {
      const double r = std::hypot(x - hw, y - hw) * pitch / dr;
      const int i = std::min(nr - 2, static_cast<int>(r));
      const double t = std::min(1.0, r - i);
      return (1 - t) * P[static_cast<size_t>(i)] + t * P[static_cast<size_t>(i) + 1];
   };
   if (M != 1.0)
   {
      // Per plane (dz): the excitation spot's FWHM there, w (from its radial profile).
      // - w > 8 a: the M = 1 formula h_em P (the shifts p / M and (1 - 1/M) p are under a / w of the widths: the shape
      //   within ~2 %; the sum is the M = 1 one anyway).
      // - else the disk's quadrature, rings of points about s apart, s an eighth of the narrower of the two factors'
      //   widths in p (h_ex over p / M: M w; h_em over (1 - 1/M) p: ~1.2 w / |1 - 1/M|), between 0.1 a and a / 2, over
      //   the box of half side 3 w + a about the centre; the M = 1 formula outside it (both factors' tails far apart).
      // Each plane's sum is then set to the M = 1 one, which is exact for every M: int K du = int_{|p| < a} (h_ex *
      // h_em)(p) dp, the correlation at p / M + (1 - 1/M) p = p (the quadrature alone was 1-4 % high at this spacing).
      // Each point is two shifted copies with fixed sub-sample fractions: h_ex laid out on the box's grid (with a
      // margin of the largest shift) and the emission plane, each read bilinearly, then multiplied and added.
      constexpr double kPi = 3.14159265358979323846;
      const double c = 1.0 - 1.0 / M;
      const double drx = pitch / 2;
      const int mg = static_cast<int>(std::ceil(aUm / M / pitch)) + 2;
      const int nx = static_cast<int>(std::ceil((hw + mg) * std::sqrt(2.0) * pitch / drx)) + 3;
      struct Pt { double ex, ey, gx, gy, w; };   // h_ex's offset p / M (um), h_em's c p (grid samples), area (um^2)
      ParallelFor(static_cast<unsigned>(nz), [&](unsigned iz) {
         const double dz = std::fabs((static_cast<int>(iz) - nz / 2) * base.zStepNm / 1000.0);
         const std::vector<float>& src = base.Planes()[iz];
         std::vector<float>& out = d.planes[iz];
         std::vector<double> P;
         passOf(static_cast<int>(iz), P);
         std::vector<double> hx(static_cast<size_t>(nx), 0.0), one;
         for (int l = 0; l < sc->LineCount(); ++l)
         {
            if (!(w[static_cast<size_t>(l)] > 0))
               continue;
            sc->Spot(l).RadialProfile(dz, drx, nx, one);
            for (int i = 0; i < nx; ++i)
               hx[static_cast<size_t>(i)] += w[static_cast<size_t>(l)] * one[static_cast<size_t>(i)];
         }
         int ih = 1;
         while (ih < nx && hx[static_cast<size_t>(ih)] > 0.5 * hx[0])
            ++ih;
         const double wEx = 2.0 * ih * drx;
         // the M = 1 formula, the whole plane (the box overwrites its part)
         std::vector<double> acc(static_cast<size_t>(S) * S);
         for (int y = 0; y < S; ++y)
            for (int x = 0; x < S; ++x)
               acc[static_cast<size_t>(y) * S + x] = src[static_cast<size_t>(y) * S + x] * passAt(P, x, y);
         if (wEx <= 8.0 * aUm)
         {
            const double wEm = std::fabs(c) > 1e-9 ? 1.2 * wEx / std::fabs(c) : 1e9;
            const double sp = std::min(aUm / 2, std::max(0.1 * aUm, std::min(M * wEx, wEm) / 8));
            std::vector<Pt> pts;
            const int nRing = std::max(1, static_cast<int>(std::ceil(aUm / sp)));
            for (int i = 0; i < nRing; ++i)
            {
               const double r0 = aUm * i / nRing, r1 = aUm * (i + 1) / nRing, r = 0.5 * (r0 + r1);
               const int nPhi = std::max(3, static_cast<int>(std::ceil(2 * kPi * r / sp)));
               const double area = kPi * (r1 * r1 - r0 * r0) / nPhi;
               for (int k = 0; k < nPhi; ++k)
               {
                  const double ph = 2 * kPi * (k + 0.5 * (i % 2)) / nPhi, px = r * std::cos(ph), py = r * std::sin(ph);
                  pts.push_back({ px / M, py / M, c * px / pitch, c * py / pitch, area });
               }
            }
            // the box: samples b0 .. b1 - 1 on both axes; HX on the box + mg on each side
            const int B = std::min(hw, static_cast<int>(std::ceil((3.0 * wEx + aUm) / pitch)));
            const int b0 = hw - B, b1 = hw + B + 1, nb = b1 - b0, G = nb + 2 * mg;
            std::vector<double> HX(static_cast<size_t>(G) * G);
            for (int y = 0; y < G; ++y)
               for (int x = 0; x < G; ++x)
               {
                  const double rr = std::hypot(x - B - mg, y - B - mg) * pitch / drx;
                  const int i = std::min(nx - 2, static_cast<int>(rr));
                  const double t = std::min(1.0, rr - i);
                  HX[static_cast<size_t>(y) * G + x] = hx[static_cast<size_t>(i)] + t * (hx[static_cast<size_t>(i) + 1] - hx[static_cast<size_t>(i)]);
               }
            for (int y = b0; y < b1; ++y)
               std::fill(acc.begin() + static_cast<size_t>(y) * S + b0, acc.begin() + static_cast<size_t>(y) * S + b1, 0.0);
            for (const Pt& q : pts)
            {
               // h_ex at u - p / M: HX at (x - b0 + mg - ex / pitch); the emission at (x + gx).
               const double hxs = mg - q.ex / pitch, hys = mg - q.ey / pitch;
               const int hx0 = static_cast<int>(std::floor(hxs)), hy0 = static_cast<int>(std::floor(hys));
               const double hfx = hxs - hx0, hfy = hys - hy0;
               const int ex0 = static_cast<int>(std::floor(q.gx)), ey0 = static_cast<int>(std::floor(q.gy));
               const double efx = q.gx - ex0, efy = q.gy - ey0;
               // the emission's samples in range: 0 <= x + ex0 and x + ex0 + 1 < S
               const int xlo = std::max(b0, -ex0), xhi = std::min(b1, S - 1 - ex0);
               const int ylo = std::max(b0, -ey0), yhi = std::min(b1, S - 1 - ey0);
               for (int y = ylo; y < yhi; ++y)
               {
                  const double* h0 = &HX[static_cast<size_t>(y - b0 + hy0) * G + hx0];   // (column x - b0)
                  const double* h1 = h0 + G;
                  const float* e0 = &src[static_cast<size_t>(y + ey0) * S + ex0];
                  const float* e1 = e0 + S;
                  double* o = &acc[static_cast<size_t>(y) * S];
                  for (int x = xlo; x < xhi; ++x)
                  {
                     const int xb = x - b0;
                     const double hex = (1 - hfy) * ((1 - hfx) * h0[xb] + hfx * h0[xb + 1]) + hfy * ((1 - hfx) * h1[xb] + hfx * h1[xb + 1]);
                     const double em = (1 - efy) * ((1 - efx) * e0[x] + efx * e0[x + 1]) + efy * ((1 - efx) * e1[x] + efx * e1[x + 1]);
                     o[x] += q.w * hex * em;
                  }
               }
            }
         }
         // the plane's sum = the M = 1 pass's
         double want = 0.0, have = 0.0;
         for (int y = 0; y < S; ++y)
            for (int x = 0; x < S; ++x)
            {
               want += src[static_cast<size_t>(y) * S + x] * passAt(P, x, y);
               have += acc[static_cast<size_t>(y) * S + x];
            }
         const double k = have > 0 ? want / have : 0.0;
         for (size_t j2 = 0; j2 < acc.size(); ++j2)
            out[j2] = static_cast<float>(acc[j2] * k);
      });
   }
   else
   ParallelFor(static_cast<unsigned>(nz), [&](unsigned iz) {
      std::vector<double> P;
      passOf(static_cast<int>(iz), P);
      std::vector<float>& pl = d.planes[iz];
      for (int y = 0; y < S; ++y)
         for (int x = 0; x < S; ++x)
         {
            float& v = pl[static_cast<size_t>(y) * S + x];
            v = static_cast<float>(v * passAt(P, x, y));
         }
   });
   PsfKernelCache K = base;
   K.halo.reset();
   K.SetData(std::move(d));
   TimingLog("fl.pinhole-kernel", TimingSince(tk));
   std::lock_guard<std::mutex> lk(mu);
   memo.push_front({ base.Serial(), aUm, pixelNm, w, light, K, rescan });
   while (memo.size() > 6)
      memo.pop_back();
   return K;
}

// A pinhole kernel's pass at a defocus dzUm (the light of a dye that far from the focus that reaches the camera, per
// detected photon without one): its planes' sums, linear between them; beyond the stack the geometric 1 / z^2 from
// its end plane.
struct PinholePass
{
   std::vector<double> sums;   // per plane
   double zStepUm = 0;
   void Of(const PsfKernelCache& K)
   {
      // (memoised by the kernel's serial: a live frame's movie finds its kernels in the memo, the sums too)
      static std::mutex mu;
      static std::list<std::pair<uint64_t, std::vector<double>>> memo;
      zStepUm = K.zStepNm / 1000.0;
      {
         std::lock_guard<std::mutex> lk(mu);
         for (const auto& e : memo)
            if (e.first == K.Serial())
            {
               sums = e.second;
               return;
            }
      }
      const auto& planes = K.Planes();
      sums.assign(planes.size(), 0.0);
      ParallelFor(static_cast<unsigned>(planes.size()), [&](unsigned z) {
         double s = 0.0;
         for (float v : planes[z])
            s += v;
         sums[z] = s;
      });
      std::lock_guard<std::mutex> lk(mu);
      memo.emplace_front(K.Serial(), sums);
      while (memo.size() > 8)
         memo.pop_back();
   }
   bool Empty() const { return sums.empty(); }
   double At(double dzUm) const
   {
      if (sums.empty())
         return 1.0;
      const int nz = static_cast<int>(sums.size()), c = nz / 2;
      const double zEnd = std::max(1e-9, std::min(c, nz - 1 - c) * zStepUm);
      if (std::fabs(dzUm) > zEnd || zStepUm <= 0)
      {
         const double end = dzUm < 0 ? sums.front() : sums.back();
         const double r = zEnd / std::max(zEnd, std::fabs(dzUm));
         return end * r * r;
      }
      const double u = c + dzUm / zStepUm;
      const int i = std::max(0, std::min(nz - 2, static_cast<int>(std::floor(u))));
      const double t = std::min(1.0, std::max(0.0, u - i));
      return (1 - t) * sums[static_cast<size_t>(i)] + t * sums[static_cast<size_t>(i) + 1];
   }
   // Its integral over defocus [lo, hi] (um): the light a uniform layer passes, per its photons per um.
   double Integral(double lo, double hi) const
   {
      if (!(hi > lo))
         return 0.0;
      if (sums.empty())
         return hi - lo;
      const int nz = static_cast<int>(sums.size()), c = nz / 2;
      const double zEnd = std::max(1e-9, std::min(c, nz - 1 - c) * zStepUm);
      double s = 0.0;
      // Beyond the stack: end x zEnd^2 / z^2, exactly.
      auto tail = [&](double z1, double z2, double end) { return end * zEnd * zEnd * (1.0 / z1 - 1.0 / z2); };
      if (hi > zEnd)
      {
         s += tail(std::max(lo, zEnd), hi, sums.back());
         hi = std::min(hi, zEnd);
      }
      if (lo < -zEnd)
      {
         s += tail(std::max(zEnd, -hi), -lo, sums.front());
         lo = std::max(lo, -zEnd);
      }
      if (hi > lo)
      {
         const int n = std::max(1, static_cast<int>(std::ceil((hi - lo) / std::max(1e-6, zStepUm / 2))));
         const double h = (hi - lo) / n;
         for (int i = 0; i < n; ++i)
            s += h * At(lo + (i + 0.5) * h);
      }
      return s;
   }
};

namespace {

// Movies made by one process (the cli; the viewer's worker, one after the
// other) share one world, one BrightField scene and the mean-field scenes,
// so a repeat, or a new focus, frame count, PSF or noise setting, reuses the
// built cells, microtubules, dyes, dye tiles and spectra. The answers are
// the same as with fresh objects (every answer of the core is a pure
// function of seed, params, labels and window; the caches are for speed
// only); a mutex keeps concurrent callers serial.
struct MapEntries;
// SetLiveAsyncBasis.
static std::atomic<bool> g_liveAsyncBasis{false};
// SetScopeShortcuts.
static std::atomic<bool> g_scopeShortcuts{true};

struct MeanFieldSlot
{
   PlaneConvolution scene;
   std::unique_ptr<PlanePsf> psf;
   PsfKernelCache psfCache;
   int upscale = 0;
   double gauss[4] = { 0, 0, 0, 0 };
   bool gpuMode = false, has = false;
   // The accelerator could not keep the scene's planes (PlaneConvolution::AccelTooBig): the population's scenes are the
   // CPU's from then on (a new scene on the GPU's grid would first fail there and be made again).
   bool accelTooBig = false;
   long psfVersion = 0;
   // AnchorMeanField: the pose (FOV origin, world um) the scene is kept at.
   bool anchored = false;
   double anchorX = 0, anchorY = 0;
   // A varying pattern's state scene: the first frame of the movie that used it last (BuildMeanFieldNode).
   long frame0 = 0;
   bool frame0Set = false;
   // A host's map (MapEntriesFor): the grid (geometry) and lattice its entries were made for, each grid cell's place
   // between them (the scene's weight map), and the population's weight entries by (map, grid, population).
   std::vector<double> tileGeom;
   std::shared_ptr<const BleachWeightMap> cellMap;
   std::vector<double> entKey;
   std::shared_ptr<const MapEntries> ent;
};

#if !defined(__EMSCRIPTEN__)
// Dye counts (the mean-field switch's nZ, nSlab, nZLit; Survey's heights) from a dye index (2026-10-29): every dye of a
// rect -- height, x, y by structure in 1 um world bins, each bin sorted by height -- counts any rect inside it at any
// heights exactly as the core's ForEachDye filters (x0 <= x < x1, y0 <= y < y1, zLo <= z < zHi), so a count =
// Density3d's with one bin: a bin inside the rect by its sorted heights, a bin the rect's edge cuts dye by dye. Until
// 2026-10-29: a column of heights per exact rect, the core for any other rect -- 70-90 ms of every live WideField frame
// under drift, and two columns (0.8 s) at a pose's first z step.
struct DyeIndex
{
   double rect[4] = { 0, 0, 0, 0 };   // whole um: x in [rect[0], rect[2]), y in [rect[1], rect[3])
   uint64_t version = 0;              // MovieCache::dyeVersion
   long bx0 = 0, by0 = 0, nbx = 0, nby = 0;
   struct Dye
   {
      double z, x, y;
   };
   struct Dyes
   {
      std::vector<uint32_t> start;   // per bin (column-major: (bx - bx0) nby + by - by0), then the end
      std::vector<Dye> v;            // by bin, in each by height
   };
   std::vector<Dyes> s;   // per structure
   static bool Below(const Dye& d, double z) { return d.z < z; }
   static bool Above(double z, const Dye& d) { return z < d.z; }
   bool Covers(double x0, double y0, double x1, double y1) const
   {
      return x0 >= rect[0] && y0 >= rect[1] && x1 <= rect[2] && y1 <= rect[3];
   }
   // The distance from the rect to the index's edge (negative: not covered).
   double Margin(double x0, double y0, double x1, double y1) const
   {
      return std::min(std::min(x0 - rect[0], y0 - rect[1]), std::min(rect[2] - x1, rect[3] - y1));
   }
   // Calls fn(begin, end, full) with the dyes of structure st in [zLo, zHi) per bin the rect meets: full when the bin
   // lies inside it (every dye passes the x and y filter).
   template <class Fn>
   void Bins(int st, double x0, double y0, double x1, double y1, double zLo, double zHi, Fn fn) const
   {
      if (st < 0 || static_cast<size_t>(st) >= s.size() || !(x1 > x0) || !(y1 > y0))
         return;
      const Dyes& d = s[static_cast<size_t>(st)];
      const long ax = static_cast<long>(std::floor(x0)), bx = static_cast<long>(std::ceil(x1));
      const long ay = static_cast<long>(std::floor(y0)), by = static_cast<long>(std::ceil(y1));
      for (long ix = ax; ix < bx; ++ix)
      {
         const bool fx = static_cast<double>(ix) >= x0 && static_cast<double>(ix + 1) <= x1;
         for (long iy = ay; iy < by; ++iy)
         {
            const bool fy = static_cast<double>(iy) >= y0 && static_cast<double>(iy + 1) <= y1;
            const size_t b = static_cast<size_t>((ix - bx0) * nby + (iy - by0));
            const Dye* lo = std::lower_bound(d.v.data() + d.start[b], d.v.data() + d.start[b + 1], zLo, Below);
            const Dye* hi = std::lower_bound(lo, d.v.data() + d.start[b + 1], zHi, Below);
            if (hi > lo)
               fn(lo, hi, fx && fy);
         }
      }
   }
   static bool In(const Dye& p, double x0, double y0, double x1, double y1)
   {
      return p.x >= x0 && p.x < x1 && p.y >= y0 && p.y < y1;
   }
   long Count(int st, double x0, double y0, double x1, double y1, double zLo, double zHi) const
   {
      long n = 0;
      Bins(st, x0, y0, x1, y1, zLo, zHi, [&](const Dye* b, const Dye* e, bool full) {
         if (full)
            n += static_cast<long>(e - b);
         else
            for (const Dye* p = b; p < e; ++p)
               n += In(*p, x0, y0, x1, y1) ? 1 : 0;
      });
      return n;
   }
};

// The index over the whole-um bins [bx0, bx0 + nbx) x [by0, by0 + nby) of source's world. In strips of 4 bin columns
// (half-open in x as the core's filter, so each dye is in one strip, and a strip's bins are consecutive), one strip's
// sites at a time: a whole rect's at once (5 doubles per dye, and the core's own copy) took > 1 GB for the ~7 M dyes of
// a 48 um WideField field, past the viewer's 2 GB WASM heap (2026-10-16). parallel: the bins sorted on the pool. False
// on a core failure or when cancel is set.
bool BuildDyeIndex(SampleSource& source, long bx0, long by0, long nbx, long nby, bool parallel,
                   const std::atomic<bool>* cancel, DyeIndex& ix, const char* phase)
{
   constexpr long kStripBins = 4;
   const double inf = std::numeric_limits<double>::infinity();
   const auto t0 = TimingClock::now();
   ix = DyeIndex();
   ix.bx0 = bx0;
   ix.by0 = by0;
   ix.nbx = nbx;
   ix.nby = nby;
   ix.rect[0] = static_cast<double>(bx0);
   ix.rect[1] = static_cast<double>(by0);
   ix.rect[2] = static_cast<double>(bx0 + nbx);
   ix.rect[3] = static_cast<double>(by0 + nby);
   std::vector<double> rows;
   std::vector<uint32_t> key, at, runHist;
   std::vector<size_t> base;   // per structure: its first slot in this strip, less at[] of its first bin
   size_t dyes = 0;
   double sitesSec = 0;
   for (long c0 = 0; c0 < nbx; c0 += kStripBins)
   {
      if (cancel && cancel->load())
         return false;
      const long c1 = std::min(nbx, c0 + kStripBins);
      const auto tS = TimingClock::now();
      if (!source.Sites(static_cast<double>(bx0 + c0), ix.rect[1], static_cast<double>(bx0 + c1), ix.rect[3], -inf, inf,
                        rows))
         return false;
      sitesSec += TimingSince(tS);
      const size_t n = rows.size() / ISC_SITE_STRIDE, nb = static_cast<size_t>((c1 - c0) * nby);
      size_t nst = ix.s.size();
      for (size_t i = 0; i < n; ++i)
         nst = std::max(nst, static_cast<size_t>(rows[i * ISC_SITE_STRIDE + 4]) + 1);
      // A structure first seen in this strip: the bins before are empty.
      while (ix.s.size() < nst)
      {
         ix.s.emplace_back();
         ix.s.back().start.assign(static_cast<size_t>(c0 * nby) + 1, 0);
      }
      // By (structure, bin) (counting sort), then each bin by height. In runs of rows (2026-11-29, on all cores when
      // parallel): each run counts its keys, a run's rows go after the earlier runs' of the same key -- the slots
      // the one loop over the rows gave.
      key.resize(n);
      at.assign(nst * nb + 1, 0);
      constexpr size_t kRun = 1 << 16;
      const size_t nRuns = (n + kRun - 1) / kRun, nk = nst * nb;
      runHist.assign(nRuns * nk, 0);
      std::atomic<bool> bad{ false };
      auto countRun = [&](size_t c) {
         uint32_t* h = runHist.data() + c * nk;
         const size_t e = std::min(n, (c + 1) * kRun);
         for (size_t i = c * kRun; i < e; ++i)
         {
            const double* r = &rows[i * ISC_SITE_STRIDE];
            const long bx = static_cast<long>(std::floor(r[0])) - bx0 - c0;
            const long by = static_cast<long>(std::floor(r[1])) - by0;
            if (bx < 0 || bx >= c1 - c0 || by < 0 || by >= nby)
            {
               bad.store(true);   // (the core's filter says it cannot be)
               return;
            }
            key[i] = static_cast<uint32_t>(static_cast<size_t>(r[4]) * nb + static_cast<size_t>(bx * nby + by));
            h[key[i]]++;
         }
      };
      if (parallel)
         ParallelFor(static_cast<unsigned>(nRuns), [&](unsigned c) { countRun(c); });
      else
         for (size_t c = 0; c < nRuns; ++c)
            countRun(c);
      if (bad.load())
         return false;
      // (a run's histogram becomes its keys' first slots, relative to the key's first)
      for (size_t k = 0; k < nk; ++k)
      {
         uint32_t sum = 0;
         for (size_t c = 0; c < nRuns; ++c)
         {
            const uint32_t v = runHist[c * nk + k];
            runHist[c * nk + k] = sum;
            sum += v;
         }
         at[k + 1] = sum;
      }
      for (size_t k = 0; k < nk; ++k)
         at[k + 1] += at[k];
      base.resize(nst);
      for (size_t st = 0; st < nst; ++st)
      {
         DyeIndex::Dyes& d = ix.s[st];
         base[st] = d.v.size();   // + at[k] - at[st nb] = bin k's first slot
         d.v.resize(d.v.size() + (at[(st + 1) * nb] - at[st * nb]));
      }
      auto placeRun = [&](size_t c) {
         uint32_t* h = runHist.data() + c * nk;
         const size_t e = std::min(n, (c + 1) * kRun);
         for (size_t i = c * kRun; i < e; ++i)
         {
            const double* r = &rows[i * ISC_SITE_STRIDE];
            const size_t st = key[i] / nb;
            ix.s[st].v[base[st] + at[key[i]] + h[key[i]]++ - at[st * nb]] = { r[2], r[0], r[1] };
         }
      };
      if (parallel)
         ParallelFor(static_cast<unsigned>(nRuns), [&](unsigned c) { placeRun(c); });
      else
         for (size_t c = 0; c < nRuns; ++c)
            placeRun(c);
      auto sortBins = [&](size_t k0, size_t k1) {
         for (size_t k = k0; k < k1; ++k)
         {
            const size_t st = k / nb, f = at[st * nb];
            DyeIndex::Dye* p = ix.s[st].v.data() + base[st];
            std::sort(p + (at[k] - f), p + (at[k + 1] - f), [](const DyeIndex::Dye& a, const DyeIndex::Dye& b) { return a.z < b.z; });
         }
      };
      if (parallel)
         ParallelFor(static_cast<unsigned>((nst * nb + 63) / 64),
                     [&](unsigned j) { sortBins(64 * size_t(j), std::min(nst * nb, 64 * (size_t(j) + 1))); });
      else
         sortBins(0, nst * nb);
      for (size_t st = 0; st < nst; ++st)
         for (size_t b = 0; b < nb; ++b)
            ix.s[st].start.push_back(static_cast<uint32_t>(base[st] + at[st * nb + b + 1] - at[st * nb]));
      dyes += n;
   }
   char b[96];
   std::snprintf(b, sizeof b, "%zu dyes, sites %.3f s", dyes, sitesSec);
   TimingLog(phase, TimingSince(t0), b);
   return true;
}
#else
// The viewer (WASM) keeps the slab columns of before the dye index (heights only, per exact rect; MovieCache): an index
// is 24 bytes per dye over a padded rect, and beside a new cell's survey it took the viewer past its 2 GB heap
// (2026-10-29: rc16's gallery job aborted; the same counts and heights either way).
// v sorted ascending, the same vector as std::sort's: bucketed by height (a bucket's index never falls as z grows), the
// buckets sorted on all cores. The ~7 M heights of a 48 um WideField column took 0.65 s in one std::sort.
void SortHeights(std::vector<double>& v)
{
   if (v.size() < (1u << 16))
   {
      std::sort(v.begin(), v.end());
      return;
   }
   const auto mm = std::minmax_element(v.begin(), v.end());
   const double lo = *mm.first, hi = *mm.second;
   if (!(hi > lo))
      return;
   const size_t B = std::min<size_t>(v.size() / 256, size_t(1) << 16);
   const double scale = static_cast<double>(B) / (hi - lo);
   auto bucket = [&](double z) { return std::min(B - 1, static_cast<size_t>((z - lo) * scale)); };
   std::vector<size_t> start(B + 1, 0);
   for (double z : v)
      start[bucket(z) + 1]++;
   for (size_t b = 0; b < B; ++b)
      start[b + 1] += start[b];
   std::vector<size_t> pos(start.begin(), start.end() - 1);
   std::vector<double> out(v.size());
   for (double z : v)
      out[pos[bucket(z)]++] = z;
   const unsigned chunks = 64;
   ParallelFor(chunks, [&](unsigned k) {
      for (size_t b = B * k / chunks; b < B * (k + 1) / chunks; ++b)
         std::sort(out.begin() + static_cast<std::ptrdiff_t>(start[b]), out.begin() + static_cast<std::ptrdiff_t>(start[b + 1]));
   });
   v.swap(out);
}
#endif

#if !defined(__EMSCRIPTEN__)
// Live (2026-10-29): a dye index made ahead, on a thread and a world of their own (a world is not thread-safe; the same
// settings give the same dyes, every dye a function of its address), so neither a focus step nor a drift waits for
// one. The world has no packed-block store (two worlds would write one file) and a small dye cache; the latest request
// replaces one not begun. Hosts that unload call DyeIndexPrefetchShutdown (it joins the thread, frees the world).
class DyeIndexPrefetch
{
public:
   static DyeIndexPrefetch& Get()
   {
      static DyeIndexPrefetch p;
      return p;
   }
   ~DyeIndexPrefetch() { Shutdown(); }

   // The index over the bins box (bx0, by0, nbx, nby) of world cf.
   void Request(const SampleSettings& cf, const long box[4])
   {
      {
         std::lock_guard<std::mutex> lk(m_);
         queued_.cf = cf;
         queued_.cf.cacheDir.clear();
         std::copy(box, box + 4, queued_.box);
         haveQueued_ = true;
         if (!worker_.joinable())
         {
            stop_ = false;
            cancel_ = false;
            worker_ = std::thread([this] { Work(); });
         }
      }
      cv_.notify_all();
   }
   // Whether an index of world cf over the rect is made, being made or asked for.
   bool Ahead(const SampleSettings& cf, double x0, double y0, double x1, double y1)
   {
      std::lock_guard<std::mutex> lk(m_);
      return (done_ && Same(doneCf_, cf) && done_->Covers(x0, y0, x1, y1)) ||
             (busy_ && Same(busyJob_.cf, cf) && JobCovers(busyJob_, x0, y0, x1, y1)) ||
             (haveQueued_ && Same(queued_.cf, cf) && JobCovers(queued_, x0, y0, x1, y1));
   }
   // An index of world cf over the rect: the one made (moved into out), else, with wait, the one being made once made.
   bool Take(const SampleSettings& cf, double x0, double y0, double x1, double y1, bool wait, DyeIndex& out)
   {
      std::unique_lock<std::mutex> lk(m_);
      if (wait && busy_ && Same(busyJob_.cf, cf) && JobCovers(busyJob_, x0, y0, x1, y1))
      {
         const auto t = TimingClock::now();
         const uint64_t job = started_;   // (not a later one the thread may begin before this one wakes)
         cv_.wait(lk, [&] { return finished_ >= job; });
         TimingLog("fl.dye-index-wait", TimingSince(t));
      }
      if (!done_ || !Same(doneCf_, cf) || !done_->Covers(x0, y0, x1, y1))
         return false;
      out = std::move(*done_);
      done_.reset();
      return true;
   }
   void Shutdown()
   {
      {
         std::lock_guard<std::mutex> lk(m_);
         stop_ = true;
         cancel_ = true;
         haveQueued_ = false;
      }
      cv_.notify_all();
      if (worker_.joinable())
         worker_.join();
      std::lock_guard<std::mutex> lk(m_);
      source_.reset();   // the world's thread pool goes with the last world (the DLL may unload)
      done_.reset();
   }

private:
   struct Job
   {
      SampleSettings cf;
      long box[4] = { 0, 0, 0, 0 };
   };
   static bool Same(const SampleSettings& a, const SampleSettings& b) { return a.SameWorld(b) && a.SameLabels(b); }
   static bool JobCovers(const Job& j, double x0, double y0, double x1, double y1)
   {
      return x0 >= j.box[0] && y0 >= j.box[1] && x1 <= j.box[0] + j.box[2] && y1 <= j.box[1] + j.box[3];
   }
   void Work()
   {
      std::unique_lock<std::mutex> lk(m_);
      for (;;)
      {
         cv_.wait(lk, [&] { return stop_ || haveQueued_; });
         if (stop_)
            return;
         busyJob_ = std::move(queued_);
         haveQueued_ = false;
         busy_ = true;
         ++started_;
         lk.unlock();
         auto ix = std::make_unique<DyeIndex>();
         std::string err;
         if (!source_)
            source_ = std::make_unique<SampleSource>();
         bool ok = source_->Configure(busyJob_.cf, err);
         if (ok && source_->World() != dyeCacheSet_)
         {
            isc_world_set_dye_cache(source_->World(), 2e6);
            dyeCacheSet_ = source_->World();
         }
         ok = ok && BuildDyeIndex(*source_, busyJob_.box[0], busyJob_.box[1], busyJob_.box[2], busyJob_.box[3], false,
                                  &cancel_, *ix, "fl.dye-index-ahead");
         lk.lock();
         busy_ = false;
         finished_ = started_;
         if (ok)
         {
            done_ = std::move(ix);
            doneCf_ = busyJob_.cf;
         }
         cv_.notify_all();
      }
   }

   std::mutex m_;
   std::condition_variable cv_;
   std::thread worker_;
   std::atomic<bool> cancel_{ false };
   bool stop_ = false, busy_ = false, haveQueued_ = false;
   uint64_t started_ = 0, finished_ = 0;   // jobs begun, done
   Job queued_, busyJob_;
   std::unique_ptr<SampleSource> source_;   // (used by the thread only)
   const IscWorld* dyeCacheSet_ = nullptr;
   std::unique_ptr<DyeIndex> done_;
   SampleSettings doneCf_;
};
#endif

// Two rects of one size, a rounding apart (CountRect, MovedColumn): um.
constexpr double kSameSizeUm = 1e-9;

struct MovieCache
{
   std::mutex mutex;
   SampleSource source;
   SampleSettings world;
   bool haveWorld = false;
   uint64_t version = 0;      // the cells (seed, params): the BrightField scene
   uint64_t dyeVersion = 0;   // the dyes too (labels): the mean-field dye tiles
   BrightfieldScene brightfield;
   // Mean-field scenes by population (structure x 4 + state).
   std::map<int, std::unique_ptr<MeanFieldSlot>> meanField;
   // MapEntriesFor's entries by key, shared by the slots (a stepping pattern's state scenes ask for the same ones), the
   // most recently made last (kSharedEntries kept).
   std::vector<std::pair<std::vector<double>, std::shared_ptr<const MapEntries>>> sharedEntries;
   bool live = false;   // the movie is a live frame (CarryRunningImages)
   // SlabQuantiles' answers by rect, heights, structure and count while dyeVersion stands (2026-11-29): the survey of a
   // light that changes with height asked for the same quantiles every frame (~50 ms at 256 px, a walk over the dye
   // index); the dyes' heights are fixed by the world and labels, so the answer is the same.
   struct QuantileMemo
   {
      uint64_t version = 0;
      double box[6] = {};
      int s = 0, K = 0;
      bool ok = false;
      std::vector<double> z;
   };
   std::vector<QuantileMemo> quantileMemos;   // the most recently used last
   static constexpr size_t kQuantileMemos = 8;
   bool SlabQuantilesKept(double x0, double y0, double x1, double y1, double zLo, double zHi, int s, int K,
                          std::vector<double>& out)
   {
      const double box[6] = { x0, y0, x1, y1, zLo, zHi };
      for (size_t i = 0; i < quantileMemos.size(); ++i)
      {
         const QuantileMemo& q = quantileMemos[i];
         if (q.version == dyeVersion && q.s == s && q.K == K && std::equal(box, box + 6, q.box))
         {
            QuantileMemo keep = q;
            quantileMemos.erase(quantileMemos.begin() + static_cast<long>(i));
            quantileMemos.push_back(keep);
            out = keep.z;
            return keep.ok;
         }
      }
      QuantileMemo q;
      q.version = dyeVersion;
      std::copy(box, box + 6, q.box);
      q.s = s;
      q.K = K;
      q.ok = SlabQuantiles(x0, y0, x1, y1, zLo, zHi, s, K, out);
      q.z = out;
      if (!q.ok)
         return false;   // (a failed query is asked again)
      quantileMemos.push_back(std::move(q));
      if (quantileMemos.size() > kQuantileMemos)
         quantileMemos.erase(quantileMemos.begin());
      return true;
   }
#if !defined(__EMSCRIPTEN__)
   // Dye counts from dye indexes (DyeIndex): each spans the rect asked grown by kDyeIndexPadUm, so the FOV's slab, a
   // live FOV that drifts (a new rect every frame) and a focus scrub share one. Live (native) keeps one made ahead
   // kDyeIndexAheadUm around the query rect (DyeIndexPrefetch), asked for when the rect comes within kDyeIndexLowUm of
   // the edge of every index made or asked for. -1 on a core failure.
   std::vector<DyeIndex> dyeIndexes;   // the most recently made last
   static constexpr size_t kDyeIndexes = 2;
   static constexpr double kDyeIndexPadUm = 2.0;
   static constexpr double kDyeIndexNearUm = 1.0;   // live: a rect this close to one counted before is a moving FOV
#if !defined(__EMSCRIPTEN__)
   static constexpr double kDyeIndexAheadUm = 4.0, kDyeIndexLowUm = 2.5;
#endif
   const DyeIndex& KeepIndex(DyeIndex&& ix)
   {
      ix.version = dyeVersion;
      if (dyeIndexes.size() >= kDyeIndexes)
         dyeIndexes.erase(dyeIndexes.begin());
      dyeIndexes.push_back(std::move(ix));
      return dyeIndexes.back();
   }
   // Whether an index ahead is made, being made or asked for over the rect (live, native).
   bool IndexAhead(double x0, double y0, double x1, double y1)
   {
#if !defined(__EMSCRIPTEN__)
      return live && DyeIndexPrefetch::Get().Ahead(world, x0, y0, x1, y1);
#else
      (void)x0, (void)y0, (void)x1, (void)y1;
      return false;
#endif
   }
   void PrefetchAround(double x0, double y0, double x1, double y1)
   {
#if !defined(__EMSCRIPTEN__)
      if (!live)
         return;
      for (const DyeIndex& ix : dyeIndexes)
         if (ix.version == dyeVersion && ix.Margin(x0, y0, x1, y1) >= kDyeIndexLowUm)
            return;
      const double l = kDyeIndexLowUm, a = kDyeIndexAheadUm;
      if (DyeIndexPrefetch::Get().Ahead(world, x0 - l, y0 - l, x1 + l, y1 + l))
         return;
      long box[4] = { static_cast<long>(std::floor(x0 - a)), static_cast<long>(std::floor(y0 - a)), 0, 0 };
      box[2] = static_cast<long>(std::ceil(x1 + a)) - box[0];
      box[3] = static_cast<long>(std::ceil(y1 + a)) - box[1];
      DyeIndexPrefetch::Get().Request(world, box);
#else
      (void)x0, (void)y0, (void)x1, (void)y1;
#endif
   }
   // An index over the rect: one kept, else (live) the one made ahead (with make, waited for while being made), else
   // with make one made now.
   const DyeIndex* IndexOver(double x0, double y0, double x1, double y1, bool make)
   {
      PrefetchAround(x0, y0, x1, y1);
      for (const DyeIndex& ix : dyeIndexes)
         if (ix.version == dyeVersion && ix.Covers(x0, y0, x1, y1))
            return &ix;
#if !defined(__EMSCRIPTEN__)
      if (live)
      {
         DyeIndex ix;
         if (DyeIndexPrefetch::Get().Take(world, x0, y0, x1, y1, make, ix))
         {
            const DyeIndex& kept = KeepIndex(std::move(ix));
            PrefetchAround(x0, y0, x1, y1);
            return &kept;
         }
      }
#endif
      if (!make)
         return nullptr;
      DyeIndex ix;
      const double p = kDyeIndexPadUm;
      const long bx0 = static_cast<long>(std::floor(x0 - p)), by0 = static_cast<long>(std::floor(y0 - p));
      if (!BuildDyeIndex(source, bx0, by0, static_cast<long>(std::ceil(x1 + p)) - bx0,
                         static_cast<long>(std::ceil(y1 + p)) - by0, true, nullptr, ix, "fl.dye-index"))
         return nullptr;
      const DyeIndex& kept = KeepIndex(std::move(ix));
      PrefetchAround(x0, y0, x1, y1);
      return &kept;
   }
   // A rect no index spans is counted by the core (Density3d, one bin: the same count), the box's count kept; asked
   // again at other heights (a focus scrub), or in live close to one counted before (a drifting FOV), it gets an index
   // (live: the core still while one is made ahead). So a single movie builds none for a count it reads once (the FOV's
   // nSlab: 0.4 s of a 48 um WideField field in the viewer's WASM).
   struct SlabCount
   {
      double box[6];
      int mask;
      uint64_t version;
      long n;
   };
   std::vector<SlabCount> slabCounts;
   static constexpr size_t kSlabCounts = 16;
   long CountSlab(double x0, double y0, double x1, double y1, double zLo, double zHi, int mask)
   {
      const double rect[4] = { x0, y0, x1, y1 }, box[6] = { x0, y0, x1, y1, zLo, zHi };
      const DyeIndex* ix = IndexOver(x0, y0, x1, y1, false);
      if (!ix)
      {
         bool seen = false;
         for (const SlabCount& c : slabCounts)
         {
            if (c.version != dyeVersion)
               continue;
            if (std::equal(rect, rect + 4, c.box))
            {
               if (c.box[4] == zLo && c.box[5] == zHi)
               {
                  if (c.mask == mask)
                     return c.n;
               }
               else
                  seen = true;
            }
            else if (live)
            {
               bool near = true;
               for (int i = 0; i < 4; ++i)
                  near = near && std::fabs(c.box[i] - rect[i]) <= kDyeIndexNearUm;
               seen = seen || near;
            }
         }
         if (!seen || IndexAhead(x0, y0, x1, y1))
         {
            float one = 0;
            const long n = CountRect(x0, y0, x1, y1, zLo, zHi, mask);
            if (n >= 0)
            {
               if (slabCounts.size() >= kSlabCounts)
                  slabCounts.erase(slabCounts.begin());
               SlabCount c;
               std::copy(box, box + 6, c.box);
               c.mask = mask;
               c.version = dyeVersion;
               c.n = n;
               slabCounts.push_back(c);
            }
            return n;
         }
         ix = IndexOver(x0, y0, x1, y1, true);
         if (!ix)
            return -1;
      }
      long n = 0;
      for (size_t s = 0; s < ix->s.size(); ++s)
         if ((mask >> s) & 1)
            n += ix->Count(static_cast<int>(s), x0, y0, x1, y1, zLo, zHi);
      return n;
   }
   // The heights, sorted, of structure s's dyes in the index bins the rect's edge cuts (those inside the rect), at
   // every height: per index, rect and structure.
   struct CutMemo
   {
      const DyeIndex* ix = nullptr;
      uint64_t version = 0;
      double rect[4] = { 0, 0, 0, 0 };
      int s = 0;
      std::shared_ptr<const std::vector<double>> z;        // the bins' runs, one after another
      std::shared_ptr<const std::vector<size_t>> ends;     // run k = z[ends[k] .. ends[k + 1])
   };
   std::vector<CutMemo> cutMemos;   // the most recently made last
   CutMemo CutHeights(const DyeIndex& ix, int s, double x0, double y0, double x1, double y1)
   {
      const double rect[4] = { x0, y0, x1, y1 };
      for (const CutMemo& c : cutMemos)
         if (c.ix == &ix && c.version == ix.version && c.s == s && std::equal(rect, rect + 4, c.rect))
            return c;
      const double inf = std::numeric_limits<double>::infinity();
      auto z = std::make_shared<std::vector<double>>();
      // (Each bin's dyes are sorted by height already, so those of a bin that are in the rect are too: a run per
      // bin, z[ends[k] .. ends[k + 1]), none sorted again -- a rect that creeps under drift asks every frame, and
      // sorting the ~400 k heights of a 256 px field's edge bins was most of its survey.)
      auto ends = std::make_shared<std::vector<size_t>>(1, 0);
      ix.Bins(s, x0, y0, x1, y1, -inf, inf, [&](const DyeIndex::Dye* b, const DyeIndex::Dye* e, bool full) {
         if (full)
            return;
         for (const DyeIndex::Dye* p = b; p < e; ++p)
            if (DyeIndex::In(*p, x0, y0, x1, y1))
               z->push_back(p->z);
         if (z->size() > ends->back())
            ends->push_back(z->size());
      });
      CutMemo c;
      c.ix = &ix;
      c.version = ix.version;
      std::copy(rect, rect + 4, c.rect);
      c.s = s;
      c.z = z;
      c.ends = ends;
      if (cutMemos.size() >= 8)
         cutMemos.erase(cutMemos.begin());
      cutMemos.push_back(c);
      return c;
   }
   // The heights of structure s's dyes in the rect and [zLo, zHi) at K quantiles ((k + 1/2) / K: the m-th smallest,
   // m = floor((k + 1/2) / K n); none without dyes): the smallest height h with more than m of them at or below it, by
   // bisection over the doubles in order (their bits, sign folded), counting the bins' sorted heights.
   bool SlabQuantiles(double x0, double y0, double x1, double y1, double zLo, double zHi, int s, int K,
                      std::vector<double>& out)
   {
      out.clear();
      const DyeIndex* ix = IndexOver(x0, y0, x1, y1, true);
      if (!ix)
         return false;
      // The rect's heights in [zLo, zHi): whole bins as runs, the cut bins' dyes in the rect sorted in one -- that
      // one kept per rect at every height (CutHeights; 2026-11-29: the rect's edge bins hold ~400 k dyes at 128 px,
      // filtered and sorted again at every focus step, most of the survey's ~10 ms), its part in [zLo, zHi) here.
      std::vector<std::pair<const DyeIndex::Dye*, const DyeIndex::Dye*>> runs;
      size_t n = 0;
      ix->Bins(s, x0, y0, x1, y1, zLo, zHi, [&](const DyeIndex::Dye* b, const DyeIndex::Dye* e, bool full) {
         if (full)
         {
            runs.push_back({ b, e });
            n += static_cast<size_t>(e - b);
         }
      });
      const CutMemo cutAll = CutHeights(*ix, s, x0, y0, x1, y1);
      std::vector<std::pair<const double*, const double*>> cutRuns;
      for (size_t k = 0; k + 1 < cutAll.ends->size(); ++k)
      {
         const double* const b0 = cutAll.z->data() + (*cutAll.ends)[k];
         const double* const e0 = cutAll.z->data() + (*cutAll.ends)[k + 1];
         const double* const b = std::lower_bound(b0, e0, zLo);
         const double* const e = std::lower_bound(b, e0, zHi);
         if (e > b)
         {
            cutRuns.push_back({ b, e });
            n += static_cast<size_t>(e - b);
         }
      }
      auto key = [](double v) {
         uint64_t b;
         std::memcpy(&b, &v, sizeof b);
         return (b >> 63) ? ~b : b | (uint64_t(1) << 63);
      };
      auto value = [](uint64_t k) {
         const uint64_t b = (k >> 63) ? k & ~(uint64_t(1) << 63) : ~k;
         double v;
         std::memcpy(&v, &b, sizeof v);
         return v;
      };
      auto atOrBelow = [&](double t) {
         size_t c = 0;
         for (const auto& r : cutRuns)
            c += static_cast<size_t>(std::upper_bound(r.first, r.second, t) - r.first);
         for (const auto& r : runs)
            c += static_cast<size_t>(std::upper_bound(r.first, r.second, t, DyeIndex::Above) - r.first);
         return c;
      };
      // (Each quantile its own bisection: side by side, 2026-11-29 -- ~60 steps over every bin's heights each, most
      // of a live focus step's survey.)
      if (n > 0)
      {
         out.assign(static_cast<size_t>(K), 0.0);
         ParallelFor(static_cast<unsigned>(K), [&](unsigned k) {
            const size_t m = static_cast<size_t>((k + 0.5) / K * static_cast<double>(n));
            // atOrBelow(value(lo)) <= m < atOrBelow(value(hi)). Each run keeps the part the answer can still be in
            // (2026-11-29): the heights at or below the lower bound are counted for good (below), those above the
            // upper bound never count again, so a step searches what is left of each run, not the run -- the same
            // counts; ~60 steps over ~1700 runs' whole lengths were most of a survey on one thread.
            std::vector<std::pair<const DyeIndex::Dye*, const DyeIndex::Dye*>> rw = runs;
            std::vector<std::pair<const double*, const double*>> cw = cutRuns;
            std::vector<const DyeIndex::Dye*> ru(rw.size());
            std::vector<const double*> cu(cw.size());
            size_t below = 0;   // heights at or below the lower bound
            uint64_t lo = key(zLo) - 1, hi = key(zHi);
            while (hi - lo > 1)
            {
               const uint64_t mid = lo + (hi - lo) / 2;
               const double t = value(mid);
               size_t c = below;
               for (size_t i = 0; i < cw.size(); ++i)
               {
                  cu[i] = std::upper_bound(cw[i].first, cw[i].second, t);
                  c += static_cast<size_t>(cu[i] - cw[i].first);
               }
               for (size_t i = 0; i < rw.size(); ++i)
               {
                  ru[i] = std::upper_bound(rw[i].first, rw[i].second, t, DyeIndex::Above);
                  c += static_cast<size_t>(ru[i] - rw[i].first);
               }
               if (c > m)
               {
                  hi = mid;
                  for (size_t i = 0; i < cw.size(); ++i)
                     cw[i].second = cu[i];
                  for (size_t i = 0; i < rw.size(); ++i)
                     rw[i].second = ru[i];
               }
               else
               {
                  lo = mid;
                  below = c;
                  for (size_t i = 0; i < cw.size(); ++i)
                     cw[i].first = cu[i];
                  for (size_t i = 0; i < rw.size(); ++i)
                     rw[i].first = ru[i];
               }
            }
            out[k] = value(hi);
         });
      }
      return true;
   }
#else
   // Dye counts (the mean-field switch's nZ, nSlab, nZLit) from a column's dye heights, sorted per structure (one
   // sites query per column rect and dyeVersion): z in [zLo, zHi) and the rect as the core's ForEachDye filters, so a
   // count = Density3d's with one bin. The boxes' heights follow the focus, so a count per box (as until 2026-10-14)
   // missed at every focus step: 37-65 ms of each z step of a live WideField scrub. -1 on a core failure.
   // (2026-11-29: a moved column is its kept one's heights plus the strips entered less the strips left, each a
   // sorted piece shared with the columns it came from -- the heights are z + add - rem as a multiset --, not a new
   // list merged from the whole old one: that merge, of ~3 M heights per structure, was most of the dye count of a
   // stage move in the viewer. Past kColumnPieces pieces they are merged in, once.)
   using Heights = std::shared_ptr<const std::vector<double>>;
   struct SlabColumn
   {
      double rect[4];
      uint64_t version = 0;
      std::vector<Heights> z;                       // per structure, sorted (null: none)
      std::vector<std::vector<Heights>> add, rem;   // per structure: sorted pieces
      // The heights of structure s below t / at or below t.
      template <class Bound>
      size_t Count(size_t s, double t, Bound bound) const
      {
         size_t n = 0;
         if (s < z.size() && z[s])
            n += static_cast<size_t>(bound(z[s]->begin(), z[s]->end(), t) - z[s]->begin());
         if (s < add.size())
            for (const Heights& v : add[s])
               n += static_cast<size_t>(bound(v->begin(), v->end(), t) - v->begin());
         if (s < rem.size())
            for (const Heights& v : rem[s])
               n -= static_cast<size_t>(bound(v->begin(), v->end(), t) - v->begin());
         return n;
      }
      size_t Below(size_t s, double t) const
      {
         return Count(s, t, [](std::vector<double>::const_iterator a, std::vector<double>::const_iterator b, double v) {
            return std::lower_bound(a, b, v);
         });
      }
      size_t AtOrBelow(size_t s, double t) const
      {
         return Count(s, t, [](std::vector<double>::const_iterator a, std::vector<double>::const_iterator b, double v) {
            return std::upper_bound(a, b, v);
         });
      }
      bool Plain(size_t s) const { return (s >= add.size() || add[s].empty()) && (s >= rem.size() || rem[s].empty()); }
   };
   static constexpr size_t kColumnPieces = 24;
   // Structure s's pieces merged into its heights: the old list less each height left (once), merged with those
   // entered. False when a height left is not in the list (the column is then made anew).
   static bool CompactColumn(SlabColumn& c, size_t s)
   {
      static const std::vector<double> none;
      const std::vector<double>& old = s < c.z.size() && c.z[s] ? *c.z[s] : none;
      std::vector<double> a, r;
      for (const Heights& v : c.add[s])
         a.insert(a.end(), v->begin(), v->end());
      for (const Heights& v : c.rem[s])
         r.insert(r.end(), v->begin(), v->end());
      std::sort(a.begin(), a.end());
      std::sort(r.begin(), r.end());
      // old and the entered merged, less each height left once (one that entered since the old list was made too).
      std::vector<double> all(old.size() + a.size());
      std::merge(old.begin(), old.end(), a.begin(), a.end(), all.begin());
      std::vector<double> kept;
      kept.reserve(all.size());
      size_t j = 0;
      for (double v : all)
      {
         if (j < r.size() && r[j] == v)
         {
            ++j;
            continue;
         }
         if (j < r.size() && r[j] < v)
            return false;
         kept.push_back(v);
      }
      if (j != r.size())
         return false;
      c.z[s] = std::make_shared<const std::vector<double>>(std::move(kept));
      c.add[s].clear();
      c.rem[s].clear();
      return true;
   }
   std::vector<SlabColumn> slabColumns;
   static constexpr size_t kSlabColumns = 4;
   static constexpr double kSlabStripUm = 4;
   SlabColumn* Column(double x0, double y0, double x1, double y1)
   {
      const double rect[4] = { x0, y0, x1, y1 };
      for (SlabColumn& c : slabColumns)
         if (c.version == dyeVersion && std::equal(rect, rect + 4, c.rect))
            return &c;
      const double inf = std::numeric_limits<double>::infinity();
      SlabColumn c;
      std::copy(rect, rect + 4, c.rect);
      c.version = dyeVersion;
      if (MovedColumn(x0, y0, x1, y1, c))
      {
         if (slabColumns.size() >= kSlabColumns)
            slabColumns.erase(slabColumns.begin());
         slabColumns.push_back(std::move(c));
         return &slabColumns.back();
      }
      // In strips of kSlabStripUm (half-open in x as the core's filter, the boundaries shared, so each dye is in one
      // strip), keeping the heights only: a whole column's sites at once (5 doubles per dye, and the core's own copy)
      // took > 1 GB for the ~7 M dyes of a 48 um WideField field, past the viewer's 2 GB WASM heap (2026-10-16).
      const int strips = std::max(1, static_cast<int>(std::ceil((x1 - x0) / kSlabStripUm)));
      auto edge = [&](int k) { return k == 0 ? x0 : k == strips ? x1 : x0 + (x1 - x0) * k / strips; };
      std::vector<double> rows;
      std::vector<std::vector<double>> zs;
      for (int k = 0; k < strips; ++k)
      {
         if (!source.Sites(edge(k), y0, edge(k + 1), y1, -inf, inf, rows))
            return nullptr;
         for (size_t i = 0; i + ISC_SITE_STRIDE <= rows.size(); i += ISC_SITE_STRIDE)
         {
            const size_t s = static_cast<size_t>(rows[i + 4]);
            if (s >= zs.size())
               zs.resize(s + 1);
            zs[s].push_back(rows[i + 2]);
         }
      }
      c.z.clear();
      for (std::vector<double>& v : zs)
      {
         SortHeights(v);
         c.z.push_back(std::make_shared<const std::vector<double>>(std::move(v)));
      }
      c.add.assign(c.z.size(), {});
      c.rem.assign(c.z.size(), {});
      if (slabColumns.size() >= kSlabColumns)
         slabColumns.erase(slabColumns.begin());
      slabColumns.push_back(std::move(c));
      return &slabColumns.back();
   }
   // A moved rect's column (2026-11-13) from a kept column of the same size within half of it: its heights less those of
   // the strips the rect left, plus those of the strips it entered (the core's filter is half-open, so each dye is in
   // one piece: the same sorted heights as a column made anew). A live SIM stage move in the viewer made the survey's
   // column anew, ~220 ms. False (c untouched) when none is near, or on a core failure.
   bool MovedColumn(double x0, double y0, double x1, double y1, SlabColumn& c)
   {
      if (!ScopeShortcuts())
         return false;
      const double w = x1 - x0, h = y1 - y0;
      const SlabColumn* best = nullptr;
      double bestMove = 1.0;
      for (const SlabColumn& o : slabColumns)
         if (o.version == dyeVersion && std::fabs((o.rect[2] - o.rect[0]) - w) <= kSameSizeUm &&
             std::fabs((o.rect[3] - o.rect[1]) - h) <= kSameSizeUm)   // (within a rounding: CountRect)
         {
            const double mv = (std::fabs(o.rect[0] - x0) + std::fabs(o.rect[1] - y0)) / (0.5 * std::min(w, h));
            if (mv < bestMove)
               best = &o, bestMove = mv;
         }
      if (!best)
      {
         TimingLog("fl.column-anew.none", 0.0);
         return false;
      }
      const double inf = std::numeric_limits<double>::infinity();
      const double cx0 = best->rect[0], cy0 = best->rect[1], cx1 = best->rect[2], cy1 = best->rect[3];
      std::vector<std::vector<double>> add, rem;
      std::vector<double> rows;
      double colSites = 0, colCells = 0, colGenerate = 0, colBuilt = 0, colBlocks = 0, colDyes = 0;
      struct ColLog
      {
         double &s, &c, &g, &b, &k, &d;
         ~ColLog()
         {
            if (s > 0.02)
            {
               TimingLog("fl.column.sites", s);
               TimingLog("fl.column.cells", c);
               TimingLog("fl.column.generate", g);
            }
         }
      } colLog{ colSites, colCells, colGenerate, colBuilt, colBlocks, colDyes };
      auto take = [&](double a0, double b0, double a1, double b1, std::vector<std::vector<double>>& to) {
         if (!(a1 > a0) || !(b1 > b0))
            return true;
         const auto tS = TimingClock::now();
         if (!source.Sites(a0, b0, a1, b1, -inf, inf, rows))
            return false;
         // (what the strip's walk took in the core: the cells' assets, the dye blocks made; phases fl.column.*)
         double q[11] = { 0 };
         isc::QueryTimesOut(q, 11);
         colSites += TimingSince(tS);
         colCells += q[1];
         colGenerate += q[2];
         colBuilt += q[10];
         colBlocks += q[6];
         colDyes += static_cast<double>(rows.size() / ISC_SITE_STRIDE);
         for (size_t i = 0; i + ISC_SITE_STRIDE <= rows.size(); i += ISC_SITE_STRIDE)
         {
            const size_t st = static_cast<size_t>(rows[i + 4]);
            if (st >= to.size())
               to.resize(st + 1);
            to[st].push_back(rows[i + 2]);
         }
         return true;
      };
      // x first ([x0, x1) x [cy0, cy1)), then y; each edge by itself (take(a, b) with a >= b is empty).
      bool ok = take(x0, cy0, cx0, cy1, add) && take(cx0, cy0, x0, cy1, rem) && take(cx1, cy0, x1, cy1, add) &&
                take(x1, cy0, cx1, cy1, rem);
      ok = ok && take(x0, y0, x1, cy0, add) && take(x0, cy0, x1, y0, rem) && take(x0, cy1, x1, y1, add) &&
           take(x0, y1, x1, cy1, rem);
      if (!ok)
         return false;
      // The kept column's heights and pieces (shared), plus this move's strips as pieces.
      const size_t ns = std::max({ best->z.size(), add.size(), rem.size() });
      c.z = best->z;
      c.add = best->add;
      c.rem = best->rem;
      c.z.resize(ns);
      c.add.resize(ns);
      c.rem.resize(ns);
      for (size_t st = 0; st < ns; ++st)
      {
         if (st < add.size() && !add[st].empty())
         {
            std::sort(add[st].begin(), add[st].end());
            c.add[st].push_back(std::make_shared<const std::vector<double>>(std::move(add[st])));
         }
         if (st < rem.size() && !rem[st].empty())
         {
            std::sort(rem[st].begin(), rem[st].end());
            c.rem[st].push_back(std::make_shared<const std::vector<double>>(std::move(rem[st])));
         }
         if (c.add[st].size() + c.rem[st].size() > kColumnPieces && !CompactColumn(c, st))
         {
            TimingLog("fl.column-anew.lacks", 0.0);
            return false;   // (a height left that the column lacks: make the column anew)
         }
      }
      return true;
   }
   // A rect without a column is counted by the core (Density3d, one bin: the same count), the box's count kept; asked
   // again at other heights (a focus scrub) it gets its column. So a single movie builds no column for a count it
   // reads once (the FOV's nSlab: 0.4 s of a 48 um WideField field in the viewer's WASM).
   struct SlabCount
   {
      double box[6];
      int mask;
      uint64_t version;
      long n;
   };
   std::vector<SlabCount> slabCounts;
   long CountSlab(double x0, double y0, double x1, double y1, double zLo, double zHi, int mask)
   {
      const double rect[4] = { x0, y0, x1, y1 }, box[6] = { x0, y0, x1, y1, zLo, zHi };
      bool hasColumn = false, seen = false;
      for (const SlabColumn& c : slabColumns)
         hasColumn = hasColumn || (c.version == dyeVersion && std::equal(rect, rect + 4, c.rect));
      if (!hasColumn)
      {
         for (const SlabCount& c : slabCounts)
            if (c.version == dyeVersion && std::equal(rect, rect + 4, c.box))
            {
               if (c.box[4] == zLo && c.box[5] == zHi)
               {
                  if (c.mask == mask)
                     return c.n;
               }
               else
                  seen = true;
            }
         // (seen at other heights: the slabs between, when near; else, a focus scrub, the column below)
         const long n = CountRect(x0, y0, x1, y1, zLo, zHi, mask, !seen);
         if (n != -2)
         {
            if (n >= 0)
            {
               if (slabCounts.size() >= 4 * kSlabColumns)
                  slabCounts.erase(slabCounts.begin());
               SlabCount c;
               std::copy(box, box + 6, c.box);
               c.mask = mask;
               c.version = dyeVersion;
               c.n = n;
               slabCounts.push_back(c);
            }
            return n;
         }
      }
      const SlabColumn* col = Column(x0, y0, x1, y1);
      if (!col)
         return -1;
      long n = 0;
      for (size_t s = 0; s < col->z.size(); ++s)
         if ((mask >> s) & 1)
            n += static_cast<long>(col->Below(s, zHi)) - static_cast<long>(col->Below(s, zLo));
      return n;
   }
   // The heights of structure s's dyes in [zLo, zHi) of the column at K quantiles ((k + 1/2) / K; none without dyes).
   bool SlabQuantiles(double x0, double y0, double x1, double y1, double zLo, double zHi, int s, int K,
                      std::vector<double>& out)
   {
      out.clear();
      const SlabColumn* col = Column(x0, y0, x1, y1);
      if (!col)
         return false;
      if (s < 0 || static_cast<size_t>(s) >= col->z.size())
         return true;
      const size_t ss = static_cast<size_t>(s);
      const size_t lo = col->Below(ss, zLo), hi = col->Below(ss, zHi);
      if (col->Plain(ss))
      {
         for (int k = 0; hi > lo && k < K; ++k)
            out.push_back((*col->z[ss])[lo + static_cast<size_t>((k + 0.5) / K * static_cast<double>(hi - lo))]);
         return true;
      }
      // With pieces: the height of rank m among all (0-based) = the smallest height with more than m at or below it,
      // by bisection over the doubles in order (their bits, sign folded), as the dye index's quantiles.
      auto key = [](double v) {
         uint64_t b;
         std::memcpy(&b, &v, sizeof b);
         return (b >> 63) ? ~b : b | (uint64_t(1) << 63);
      };
      auto value = [](uint64_t q) {
         const uint64_t b = (q >> 63) ? q & ~(uint64_t(1) << 63) : ~q;
         double v;
         std::memcpy(&v, &b, sizeof v);
         return v;
      };
      for (int k = 0; hi > lo && k < K; ++k)
      {
         const size_t m = lo + static_cast<size_t>((k + 0.5) / K * static_cast<double>(hi - lo));
         uint64_t a = key(zLo) - 1, b = key(zHi);
         while (b - a > 1)
         {
            const uint64_t mid = a + (b - a) / 2;
            (col->AtOrBelow(ss, value(mid)) > m ? b : a) = mid;
         }
         out.push_back(value(b));
      }
      return true;
   }
#endif
   // A box's dye count (2026-11-13): from a kept count of the same rect size and mask nearby (moved in x and y by less
   // than half the rect, its z bounds by less than half its z range, or the same infinite ones), that count less the
   // strips and slabs the box left plus those it entered: the core's filter is half-open (x0 <= x < x1, zLo <= z < zHi),
   // so the pieces share their edges and each dye counts once -- the same number. A live stage move counted its whole
   // rect again (40-300 ms in the viewer's WASM), a first focus step there built a column of every dye's height
   // (~0.8 s for 5 M dyes). Else (none nearby) the core over the whole box when whole, or -2. -1 on a core failure.
   long CountRect(double x0, double y0, double x1, double y1, double zLo, double zHi, int mask, bool whole = true)
   {
      float one = 0;
      bool coreFailed = false;
      auto core = [&](double a0, double b0, double a1, double b1, double zl, double zh) -> long {
         if (!(a1 > a0) || !(b1 > b0) || !(zh > zl))
            return 0;
         // (what a piece's walk took in the core: phases fl.count.*)
         const auto tC = TimingClock::now();
         const long got = source.Density3d(a0, b0, a1, b1, zl, zh, 1, 1, 1, mask, &one);
         double q[11] = { 0 };
         isc::QueryTimesOut(q, 11);
         TimingLog("fl.count.core", TimingSince(tC));
         TimingLog("fl.count.generate", q[2]);
         if (got < 0)
         {
            coreFailed = true;
            return 0;
         }
         return got;
      };
      const double w = x1 - x0, h = y1 - y0;
      const bool zFinite = std::isfinite(zLo) && std::isfinite(zHi);
      const SlabCount* best = nullptr;
      double bestCost = 2.0;   // the moves as fractions of their limits
      if (ScopeShortcuts())
         for (const SlabCount& c : slabCounts)
         {
            // (The same size within a rounding, kSameSizeUm: x1 - x0 of a rect moved by the stage differs in its last
            // bit where an edge crosses a power of two -- 2, 4, 8, 16, 32 um --, and an exact test then counted the
            // whole field again, 0.5-2 s of a stage move in the viewer, 2026-11-29. The pieces below take each edge
            // by itself, so the sizes need not be equal.)
            if (c.version != dyeVersion || c.mask != mask || std::fabs((c.box[2] - c.box[0]) - w) > kSameSizeUm ||
                std::fabs((c.box[3] - c.box[1]) - h) > kSameSizeUm)
               continue;
            const double mv = (std::fabs(c.box[0] - x0) + std::fabs(c.box[1] - y0)) / (0.5 * std::min(w, h));
            double mz = 0.0;
            if (c.box[4] != zLo || c.box[5] != zHi)
            {
               if (!zFinite || !std::isfinite(c.box[4]) || !std::isfinite(c.box[5]))
                  continue;
               const double half = 0.5 * std::min(zHi - zLo, c.box[5] - c.box[4]);
               if (!(std::fabs(c.box[4] - zLo) < half && std::fabs(c.box[5] - zHi) < half))
                  continue;
               mz = (std::fabs(c.box[4] - zLo) + std::fabs(c.box[5] - zHi)) / half;
            }
            if (mv < 1.0 && mv + mz < bestCost)
               best = &c, bestCost = mv + mz;
         }
      if (!best)
      {
         if (!whole)
            return -2;
         TimingLog("fl.count.whole", 0.0);   // (no kept count nearby: the whole box)
         const long all = core(x0, y0, x1, y1, zLo, zHi);
         return coreFailed ? -1 : all;
      }
      const double cx0 = best->box[0], cy0 = best->box[1], cx1 = best->box[2], cy1 = best->box[3];
      const double cLo = best->box[4], cHi = best->box[5];
      long n = best->n;
      // x first ([x0, x1) x [cy0, cy1) at the kept z bounds), then y, then the z bounds over the new rect. Each edge
      // by itself: what the rect left there (core(a, b) with a < b counts, the other order is empty) and what it
      // entered.
      const long xl = core(x0, cy0, cx0, cy1, cLo, cHi) - core(cx0, cy0, x0, cy1, cLo, cHi);
      const long xr = core(cx1, cy0, x1, cy1, cLo, cHi) - core(x1, cy0, cx1, cy1, cLo, cHi);
      const long yl = core(x0, y0, x1, cy0, cLo, cHi) - core(x0, cy0, x1, y0, cLo, cHi);
      const long yr = core(x0, cy1, x1, y1, cLo, cHi) - core(x0, y1, x1, cy1, cLo, cHi);
      if (coreFailed)
         return -1;
      n += xl + xr + yl + yr;
      if (zLo != cLo || zHi != cHi)
      {
         // [zLo, zHi) = [cLo, cHi) + [zLo, cLo) - [cLo, zLo) + [cHi, zHi) - [zHi, cHi) (one of each pair empty)
         const long a0 = core(x0, y0, x1, y1, zLo, cLo), r0 = core(x0, y0, x1, y1, cLo, zLo);
         const long a1 = core(x0, y0, x1, y1, cHi, zHi), r1 = core(x0, y0, x1, y1, zHi, cHi);
         if (coreFailed)
            return -1;
         n += a0 - r0 + a1 - r1;
      }
      return n;
   }
   // Live: the per-dye populations' running images by population (structure x
   // 4 + state), carried from one movie to the next at the same geometry
   // (FluorescenceMovie::CarryRunningImages): the image, its geometry key and
   // the dyes in it (by identity, sorted).
   struct RunningImage
   {
      std::vector<uint64_t> key;
      std::vector<double> acc;
      std::vector<std::pair<uint64_t, BlinkEvent>> in;
      long carried = 0;   // movies since the last full build
   };
   std::map<int, RunningImage> running;
   // A host's map: each population's survey (FluorescenceMovie::Impl::Survey) by population (structure x 4 + state):
   // the clock pairs of its places the light reaches (DOSE: their epochs' bounds, nBounds each) and the count of all,
   // made per (map, query, heights, light).
   struct SurveyPoints
   {
      std::vector<double> key;
      std::vector<double> a, b, bounds;
      long n = 0;
   };
   std::map<int, SurveyPoints> surveys;
};

MovieCache& SharedMovieCache()
{
   static MovieCache c;
   return c;
}

// Configures the shared source; bumps the versions when the world (and for
// dyeVersion the labels) change.
bool ConfigureShared(MovieCache& c, const SampleSettings& cf, std::string& err)
{
   if (!c.haveWorld || !c.world.SameWorld(cf))
      ++c.version;
   if (!c.haveWorld || !c.world.SameWorld(cf) || !c.world.SameLabels(cf))
      ++c.dyeVersion;
   c.world = cf;
   c.haveWorld = true;
   if (!c.source.Configure(cf, err))
   {
      c.haveWorld = false;
      return false;
   }
   return true;
}

constexpr double kMinDetectedFraction = 1e-4;   // a (structure, state) detected less than this is skipped (no kernel)

namespace {
// The PSF's OTF at lateral frequency (qx, qy) (rad/um) per z plane of a kernel: the sum over the plane of
// K e^{-i q . r} (the planes are sum 1, r from the plane's centre). Cached per kernel and q (rounded to 1e-6 rad/um),
// 64 entries (the slide's fringes, SlideFringesFor: a live frame re-begins its movie).
std::mutex g_slideOtfMutex;
std::map<std::tuple<unsigned long long, long, long>, std::shared_ptr<const std::vector<std::complex<double>>>> g_slideOtf;
std::shared_ptr<const std::vector<std::complex<double>>> SlideOtf(const PsfKernelCache& K, double qx, double qy,
                                                                  double pixelNm)
{
   const auto key = std::make_tuple(K.data ? K.data->serial : 0ull, std::lround(qx * 1e6), std::lround(qy * 1e6));
   {
      std::lock_guard<std::mutex> lk(g_slideOtfMutex);
      auto it = g_slideOtf.find(key);
      if (it != g_slideOtf.end())
         return it->second;
   }
   const int n = K.sizeOversampled, nz = std::max(1, K.nz);
   const double pitch = pixelNm / 1000.0 / std::max(1, K.oversampling), c0 = (n - 1) / 2.0;
   std::vector<std::complex<double>> ex(static_cast<size_t>(n)), ey(static_cast<size_t>(n));
   for (int i = 0; i < n; ++i)
   {
      ex[static_cast<size_t>(i)] = std::polar(1.0, -qx * (i - c0) * pitch);
      ey[static_cast<size_t>(i)] = std::polar(1.0, -qy * (i - c0) * pitch);
   }
   auto out = std::make_shared<std::vector<std::complex<double>>>(static_cast<size_t>(nz), std::complex<double>(1.0, 0.0));
   const std::vector<std::vector<float>>& planes = K.Planes();
   ParallelFor(static_cast<unsigned>(std::min<size_t>(planes.size(), static_cast<size_t>(nz))), [&](unsigned z) {
      const std::vector<float>& P = planes[z];
      if (P.size() < static_cast<size_t>(n) * n)
         return;
      std::complex<double> s = 0.0;
      for (int j = 0; j < n; ++j)
      {
         const float* row = P.data() + static_cast<size_t>(j) * n;
         std::complex<double> r = 0.0;
         for (int i = 0; i < n; ++i)
            r += static_cast<double>(row[i]) * ex[static_cast<size_t>(i)];
         s += r * ey[static_cast<size_t>(j)];
      }
      (*out)[z] = s;
   });
   std::lock_guard<std::mutex> lk(g_slideOtfMutex);
   if (g_slideOtf.size() >= 64)
      g_slideOtf.clear();
   g_slideOtf[key] = out;
   return out;
}
} // namespace

double GaussianSigmaPx(double lambdaNm, double na, double pixelNm)
{
   return std::min(std::max(0.21 * lambdaNm / std::max(0.01, na) / pixelNm, 0.3), 20.0);
}

} // namespace

bool ScopePreviewState(const ScopeSpec& spec, ScopeStateReadout& out, std::string& err)
{
   ScopeSetup S;
   out = ScopeStateReadout();
   if (!MakeScopeSetup(spec, S, err))
      return false;
   for (int s = 0; s < static_cast<int>(S.labels.size()); ++s)
   {
      const LabelPhysics& L = S.labels[static_cast<size_t>(s)];
      const StatePhysics* st = L.main.emits ? &L.main : L.pre.emits ? &L.pre : nullptr;
      if (L.off || !st)
         continue;
      out.emits = true;
      out.detectedFraction = st->detectedFraction;
      out.lambdaNm = st->lambdaNm;
      out.detectedPerSec = st->detectedPerSec;
      out.onSecNow = L.onSecNow;
      return true;
   }
   return true;
}

bool MakeScopePsfPreview(const ScopeSpec& spec, ScopePsfPreview& out, std::string& err)
{
   ScopeStateReadout st;
   if (!ScopePreviewState(spec, st, err))
      return false;
   out = ScopePsfPreview();
   out.lambdaNm = KernelWavelengthNm(st.emits ? st.lambdaNm : 670.0);
   PsfKernelCache cache;
   if (!ScopePsfKernel(spec, out.lambdaNm, cache, err))
      return false;
   if (cache.valid)
   {
      out.oversampling = std::max(1, cache.oversampling);
      out.size = cache.sizeOversampled;
      out.nz = cache.nz;
      out.zStepNm = cache.zStepNm;
      const int camRad = cache.halfWidthOversampled / out.oversampling;
      const int n = 2 * camRad + 1;
      out.camSize = n;
      const size_t P = static_cast<size_t>(out.size) * out.size, C = static_cast<size_t>(n) * n;
      out.planes.resize(P * out.nz);
      out.cams.assign(C * out.nz, 0.0f);
      std::vector<float> img;
      for (int z = 0; z < out.nz; ++z)
      {
         std::copy(cache.Planes()[static_cast<size_t>(z)].begin(), cache.Planes()[static_cast<size_t>(z)].end(),
                   out.planes.begin() + static_cast<std::ptrdiff_t>(P * z));
         img.assign(C, 0.0f);
         SplatPlan plan;
         if (PlanSplat(cache, z, camRad, camRad, 1.0, cache.interpMode, plan))
            SplatRows(img, static_cast<unsigned>(n), static_cast<unsigned>(n), 0, n, cache, plan, 1.0);
         std::copy(img.begin(), img.end(), out.cams.begin() + static_cast<std::ptrdiff_t>(C * z));
      }
      return true;
   }
   // Gaussian: no defocus, one plane.
   const double sigma = GaussianSigmaPx(out.lambdaNm, ScopeSpecGet(spec, "na"), ScopeSpecGet(spec, "pixel-nm"));
   const int os = CappedPsfOversampling(static_cast<int>(std::min(16.0, std::max(1.0, ScopeSpecGet(spec, "psf-oversampling")))),
                                        ScopeSpecGet(spec, "pixel-nm"), ScopeSpecGet(spec, "psf-max-sample-nm"));
   const int camRad = static_cast<int>(std::ceil(4 * sigma)) + 1, n = 2 * camRad + 1;
   out.gaussian = true;
   out.oversampling = os;
   out.size = n * os;
   out.nz = 1;
   out.camSize = n;
   out.planes.resize(static_cast<size_t>(out.size) * out.size);
   for (int y = 0; y < out.size; ++y)
      for (int x = 0; x < out.size; ++x)
      {
         const double dx = (x + 0.5) / os - 0.5 - camRad, dy = (y + 0.5) / os - 0.5 - camRad;
         out.planes[static_cast<size_t>(y) * out.size + x] = static_cast<float>(std::exp(-(dx * dx + dy * dy) / (2 * sigma * sigma)));
      }
   out.cams.assign(static_cast<size_t>(n) * n, 0.0f);
   RenderGaussianPSF(out.cams, static_cast<unsigned>(n), static_cast<unsigned>(n), camRad, camRad, sigma, 1.0);
   return true;
}

namespace {

// Mean detected photons per dye of a decaying population in [t0, t1): rate x
// the integral of exp(-lambda t).
double MeanPhotons(double ratePerSec, double lambda, double t0, double t1)
{
   return lambda > 0 ? ratePerSec * (std::exp(-lambda * t0) - std::exp(-lambda * t1)) / lambda
                     : ratePerSec * (t1 - t0);
}

// A (structure, state) with its PSF and detected photons per frame.
struct Group
{
   int structure = 0;
   bool pre = false;       // role 'pre' (PALM pre state), else 'main'
   double lambdaNm = 0;
   PsfKernelCache kernel;  // !valid: the Gaussian of sigmaPx
   // kernel with the halo cut (psf-halo-cut): the blinks' splats. The
   // continuous populations keep kernel (spec/ALGORITHM.md "PSF halo cut").
   PsfKernelCache blinkKernel;
   double sigmaPx = 1;
   double detectedFraction = 0, detectedPerSec = 0, perFrame = 0;
   // The photon arrivals (PhotonArrivals.h): the state's excitation rate and fluorescence lifetime (its single-photon
   // cycle) and its detected spectrum (a photon's wavelength).
   double excitationPerSec = 0, lifetimeSec = 0;
   WavelengthSampler colour;
   ExcitationShares shares;   // its state's excitation per laser line (Excitation.h)
   // The binned blink regime's grid and kernel spectra (main groups).
   BinnedBlinkRenderer binned;
   // The blink mean-field regime (main groups of a blinking label): the label
   // mode, its dyes in the z range / focal slab, the kinetics on the reference
   // clock (start-sec, or a host's map at the FOV centre: the clock at frame 0
   // and its rate, clock seconds per second) and which frames render
   // mean-field (no events drawn for them).
   int mode = 0;
   long nZ = 0, nSlab = 0;
   std::vector<BlinkKineticsSegment> refSegs;
   double refClock = 0, refRate = 1;
   std::vector<char> mfFrame;
   bool anyMf = false, allMf = false;
};

// A group as the ground truth names it (GroundTruth.h): its target, dye, mode, the detected light's wavelength and
// emitted photons per detected one.
GroundTruth::Label GroundTruthLabel(const ScopeSetup& S, const Group& g)
{
   GroundTruth::Label l;
   l.structure = g.structure;
   l.pre = g.pre;
   for (int t = 0; t < TargetCount(); ++t)
      if (TargetAt(t).structure == g.structure)
         l.target = TargetAt(t).name;
   if (g.structure >= 0 && g.structure < static_cast<int>(S.labels.size()))
   {
      const LabelPhysics& L = S.labels[static_cast<size_t>(g.structure)];
      l.dye = L.eff.dye.name ? L.eff.dye.name : "";
      l.mode = DyeModeNames()[static_cast<size_t>(L.mode)];
      const StatePhysics& st = g.pre ? L.pre : L.main;
      l.emittedPerDetected = st.detectedPerSec > 0 ? st.emissionPerSec / st.detectedPerSec : 0;
   }
   l.wavelengthNm = g.lambdaNm;
   return l;
}

// The mean-field image of a population: its scene, the scene's spec at the spec's focus and its images.
struct MeanFieldNode
{
   MeanFieldSlot* slot = nullptr;
   PlaneConvolutionSpec ws;
   // A structured pattern stepping with the frame: the node's pattern state (Impl::StateOf; one node per state the
   // movie's frames take, its scene under that state's plane factor), the scene's focus, and wb0 in its basis.
   long patternState = 0;
   double sceneZ = 0;
   PlaneConvolution::DecayAnchor anchor;
   bool anchored = false;
   std::vector<float> image;                       // W x H photons per (photon per dye), at the spec's z
   std::map<double, std::vector<float>> imageAt;   // ... at other z (a host's z sequence)
   // Drift: the mean-field images (with spectra) at the focus-grid foci, by world focus; a weighted scene's basis at
   // each anchored at driftAnchor (the weights of the frame that set it).
   std::map<double, PlaneImages> driftImages;
   std::vector<float> driftAnchor;
   bool driftAnchored = false;
   // The scene's basis serial after it was anchored at driftAnchor (0: not yet): a new focus takes that basis' images.
   unsigned long long driftBasisSerial = 0;
   bool deferred = false;   // a weighted scene's images left to the GPU host (BuildMeanField)
   // A stepping pattern's state drawn in fewer of the movie's frames than a bleach basis has images: each of its frames
   // made alone at its own weights (PlaneConvolution::RenderExact; BuildMeanFieldNode).
   bool perFrame = false;
   // A live frame of a stepping pattern's state: PlaneConvolution::RenderFrameProgressive (BuildMeanFieldNode).
   bool progressive = false;
   // AnchorMeanField: the scene's images go to the FOV shifted by these (grid cells).
   bool shifted = false;
   double shiftX = 0, shiftY = 0;
};

// A population's weight entries on its mean-field scene under a host's clock map (MapEntriesFor, 2026-10-15): on the
// lattice of the structure's map (its finest grid's nodes, ((tx + 1/2) h, (ty + 1/2) h), h <= kLightTileUm) over the
// scene's grid and one node beyond (the slot's cellMap: each grid cell reads them log-bilinearly, as a dye reads the
// map), per height band when the map changes with height (edges: world um between the bands, SetWeightBands), each
// entry's clock pair (ClockPairAt) at its node and its band's middle dye plane, band-major ((band x nty + ty) x ntx +
// tx). A rate population's decay per entry (rates; null when it is the same everywhere: decay0) is fixed while the map
// is.
struct MapEntries
{
   size_t ntx = 0, nty = 0, nb = 1;
   std::vector<double> edges;
   std::vector<double> a, b;
   size_t nBounds = 0;   // DOSE: its epochs' bounds per entry (epochs - 1)
   std::vector<double> bounds;
   std::shared_ptr<const std::vector<float>> rates;
   double decay0 = 0;
   // The map changes with height (zDep): the bands hold for [tqSec, tqSec + 2 span], the next window's entries are
   // those of tqSec + span (a live state's next basis is made ahead for them, 2026-11-11).
   bool zDep = false;
   double tqSec = 0.0;
   size_t Count() const { return a.size(); }
   const double* Bounds(size_t i) const { return nBounds ? &bounds[i * nBounds] : nullptr; }
};

// A continuous population (WideField dyes, a PALM pre state, the dSTORM
// initial ON): mean-field or per dye per frame.
struct Population
{
   int structure = 0, state = 0;
   size_t group = 0;
   double lambda = 0, budget = 0, emissionPerSec = 0, rate = 0;
   long nZ = 0, nSlab = 0;
   long nZLit = 0;   // nZ at the places the light reaches (a host's map: Survey; the mean-field switch)
   bool meanFieldAt0 = false, needWindows = false;
   // A host's map (Survey): the survival at frame 0 averaged over the places the light reaches, and the decay rate
   // averaged with the survival as its weight (the mean-field switch: meanSurvival exp(-surveyRate t)).
   bool surveyed = false;
   double meanSurvival = 1.0, surveyRate = 0.0;
   // A map: the mean-field image is frame 0's photons with each weight entry at its own clock (ent; wb0: mean photons
   // per dye); frame f is it x exp(-decay f exposure), or with rates each entry at its own (RateWeightedFrame). lam:
   // each epoch's decay rate per clock second (PopulationLambda under the epoch's labels).
   bool weighted = false;
   std::shared_ptr<const MapEntries> ent;
   std::vector<float> wb0;
   std::shared_ptr<const std::vector<float>> rates;
   double decay = 0;
   std::vector<double> lam;
   std::vector<BlinkEvent> wins;
   // Its mean-field image (meanFieldAt0): one node.
   std::vector<MeanFieldNode> mf;
   bool mfBuilt = false;
   std::vector<double> acc;         // the running image of the per-dye path
   long accFrame = -1;
   double accZ = 0;                 // the z the running image was made at
   double accDx = 0, accDy = 0;     // ... and the sample drift (px)
   long meanFieldFrames = 0, perDyeFrames = 0;
   // A blink population (state ISC_STATE_BLINK, the blink mean-field regime):
   // the label mode, its kinetics on its clock (unweighted: the clock at the
   // FOV centre at frame 0 and its rate), and the focus the weighted scene is
   // at.
   int mode = 0;
   std::vector<BlinkKineticsSegment> blinkSegs;
   double blinkClock = 0, blinkRate = 1;
   // A weighted blink population: the weight entries its scene's dye cells read (PlaneConvolution::UsedWeights; the
   // others stay 0: each costs a Markov chain per frame).
   std::vector<uint8_t> used;
   // A blink mode's continuous dyes (dSTORM's initial ON, PALM's pre state) under a varying pattern at the cycle-mean
   // light (sim-frame-pattern-continuous 0): one mean-field node (pattern state -1), the dyes' excitation the mean.
   bool meanLight = false;
};

// A population's decay rate under a label's physics (per second): the
// WideField dyes' bleaching, the dSTORM initial ON's end, the PALM pre state's
// activation and bleaching.
double PopulationLambda(int state, const LabelPhysics& L)
{
   if (state == ISC_STATE_ALWAYS_ON)
      return L.photonBudget > 0 ? L.main.emissionPerSec / L.photonBudget : 0;
   if (state == ISC_STATE_INITIAL_ON)
      return L.initialOnSec > 0 ? 1 / L.initialOnSec : std::numeric_limits<double>::infinity();
   return L.kActPerSec + (L.prePhotonBudget > 0 ? L.pre.emissionPerSec / L.prePhotonBudget : 0);
}

// ---- a host's clock map (photons/ClockMapView.h; spec/ALGORITHM.md "Exact light history") ----
// A dye's clock there is a pair (a, b) at its place (ClockPairAt): its clock, or hazard, at T = tOpen and its rate
// per second after. Per mode:
//   GLOBAL (DNA-PAINT; a structure no light excites): the sample's time T itself;
//   DOSE (dSTORM, WideField): the dose a + b (T - tOpen), epoch e > 0 from the place's dose bound[e - 1] on; b = 0
//     (no light now): frozen, no photons;
//   ACTIVATION (PALM): the activation hazard a + b (T - tOpen) (a continuous population: its pre state, with the
//     photon budget's bleaching); the blinks run in T after their activation.

// Whether a structure's clock changes with the height (TIRF's depth tables, HILO's shear).
bool MapZDependent(const ClockMapView& m, int st)
{
   const MapClock& mc = m.s[static_cast<size_t>(st)];
   auto dep = [](const MapField& f) {
      for (const MapTerm& t : f)
         if (t.depth >= 0 || t.sx != 0.0 || t.sy != 0.0)
            return true;
      return false;
   };
   bool z = dep(mc.total) || dep(mc.rate) || dep(mc.bleachTotal) || dep(mc.bleachRate);
   for (const MapField& f : mc.bound)
      z = z || dep(f);
   for (const MapStep& p : mc.steps)
      z = z || dep(p.field);
   return z;
}

// A place's clock pair (world um) and, DOSE, its epochs' bounds (mc.bound.size() of them). blink: the blinks' (PALM:
// the activation alone), else a continuous population's (PALM's pre state: with its bleaching).
// (mc: the structure's clock, m.s[st], or its slice at z, ClockMapView::SliceAt: many places at one height.)
void ClockPairAt(const ClockMapView& m, const MapClock& mc, bool blink, double x, double y, double z, double& a,
                 double& b, double* bounds)
{
   if (mc.mode == ISC_CLOCK_GLOBAL)
   {
      a = mc.tOpen;
      b = 1.0;
      return;
   }
   if (mc.mode == ISC_CLOCK_DOSE)
   {
      a = m.Eval(mc.total, x, y, z, mc.totalC);
      b = m.Eval(mc.rate, x, y, z, mc.rateC);
      for (size_t e = 0; e < mc.bound.size(); ++e)
         bounds[e] = m.Eval(mc.bound[e], x, y, z);
      return;
   }
   a = m.HazardOf(mc, x, y, z, mc.tOpen);
   b = m.Eval(mc.rate, x, y, z, mc.rateC);
   if (!blink)
   {
      a += m.Eval(mc.bleachTotal, x, y, z);
      b += m.Eval(mc.bleachRate, x, y, z);
   }
}

void ClockPairAt(const ClockMapView& m, int st, bool blink, double x, double y, double z, double& a, double& b,
                 double* bounds)
{
   ClockPairAt(m, m.s[static_cast<size_t>(st)], blink, x, y, z, a, b, bounds);
}

// Each epoch's decay rate per clock second of a continuous population (PopulationLambda under the epoch's labels;
// none: the current spec's).
std::vector<double> EpochLambdas(const MapClock& mc, const std::vector<LabelPhysics>& cur, int st, int state)
{
   std::vector<double> lam;
   for (const MapEpoch& e : mc.epochs)
      lam.push_back(PopulationLambda(state, e.labels ? (*e.labels)[static_cast<size_t>(st)] : cur[static_cast<size_t>(st)]));
   return lam;
}

// A continuous population's decay rate per second at a place's rate b (an infinite one: 0, it has no dye left).
double PopulationDecay(const MapClock& mc, const std::vector<double>& lam, double b)
{
   if (mc.mode == ISC_CLOCK_ACTIVATION)
      return b;
   const double r = mc.mode == ISC_CLOCK_GLOBAL ? 1.0 : b, l = lam.empty() ? 0.0 : lam.back();
   return r > 0 && std::isfinite(l) ? l * r : 0.0;
}

// ... its survival at the sample's time T at a place's clock pair (bounds: DOSE's) and its decay rate per second.
void PopulationAt(const MapClock& mc, const std::vector<double>& lam, double a, double b, const double* bounds,
                  double T, double& S, double& h)
{
   if (mc.mode == ISC_CLOCK_ACTIVATION)
   {
      S = std::exp(-(a + b * (T - mc.tOpen)));
      h = b;
      return;
   }
   const bool global = mc.mode == ISC_CLOCK_GLOBAL;
   const double tau = global ? T : a + b * (T - mc.tOpen);
   const size_t n = std::min(mc.epochs.size(), lam.size());
   auto start = [&](size_t e) { return e == 0 ? 0.0 : global ? mc.epochs[e].tStart : bounds[e - 1]; };
   double H = 0.0;
   for (size_t e = 0; e < n; ++e)
   {
      const double d = (e + 1 < n ? std::min(tau, start(e + 1)) : tau) - start(e);
      if (d > 0)
         H += lam[e] * d;
   }
   S = std::exp(-H);
   h = S > 0 ? PopulationDecay(mc, lam, b) : 0.0;
}

// The mean of exp(-h t) over [0, w) times w (exact for any h >= 0: expm1, no cancellation at a small h w).
double DecayWindow(double h, double w)
{
   return h > 0 ? -std::expm1(-h * w) / h : w;
}

// ... its mean photons per dye in [T, T + expSec) (rate: detected per second at the movie's light; the excitation's
// factor is the scene's plane factor): its survival at T x the window of its decay rate per second (a place the light
// barely reaches has a clock rate near 0: no difference of exponentials, which there is rounding noise).
double PopulationPhotons(const MapClock& mc, const std::vector<double>& lam, double rate, double a, double b,
                         const double* bounds, double T, double expSec)
{
   if (mc.mode == ISC_CLOCK_ACTIVATION)
      return rate * std::exp(-(a + std::max(0.0, b) * (T - mc.tOpen))) * DecayWindow(std::max(0.0, b), expSec);
   const bool global = mc.mode == ISC_CLOCK_GLOBAL;
   if (!global && !(b > 0))
      return 0.0;   // frozen: no light
   if (lam.size() == 1)
   {
      if (!std::isfinite(lam[0]))
         return 0.0;
      const double r = global ? 1.0 : b, tau = global ? T : a + b * (T - mc.tOpen);
      return rate * std::exp(-lam[0] * tau) * DecayWindow(lam[0] * r, expSec);
   }
   double S = 0, h = 0;
   PopulationAt(mc, lam, a, b, bounds, T, S, h);
   if (!(S > 0))
      return 0.0;
   return rate * S * DecayWindow(h, expSec);
}

// A kinetics row (ISC_KIN_*) as a blink segment from t0 on.
BlinkKineticsSegment KinSegment(const double* k, double t0)
{
   BlinkKineticsSegment g;
   g.tStart = t0;
   g.activationRatePerSec = k[ISC_KIN_ACTIVATION_RATE];
   g.onSec = k[ISC_KIN_ON_SEC];
   g.offSec = k[ISC_KIN_OFF_SEC];
   g.bleachProb = k[ISC_KIN_BLEACH_PROB];
   g.initialOnSec = k[ISC_KIN_INITIAL_ON_SEC];
   return g;
}

// A blink population at a place's clock pair: its clock at the sample's time T (t), the clock's rate (clock seconds
// per second; 0: frozen, no light) and its kinetics segments on that clock (ExpectedBlinkOnSeconds). PALM: the
// activation hazard a + b (T - tOpen) as the constant rate b since a / b before T, its blinks the last epoch's (without
// activation now: the hazard a spread over [0, tOpen]).
void BlinkClockAt(const MapClock& mc, double a, double b, const double* bounds, double T, double& t, double& rate,
                  std::vector<BlinkKineticsSegment>& segs)
{
   segs.clear();
   if (mc.mode == ISC_CLOCK_GLOBAL)
   {
      t = T;
      rate = 1.0;
      for (const MapEpoch& e : mc.epochs)
         segs.push_back(KinSegment(e.kin, e.tStart));
      return;
   }
   if (mc.mode == ISC_CLOCK_DOSE)
   {
      t = a + b * (T - mc.tOpen);
      rate = b;
      for (size_t e = 0; e < mc.epochs.size(); ++e)
         segs.push_back(KinSegment(mc.epochs[e].kin, e == 0 ? 0.0 : bounds[e - 1]));
      return;
   }
   rate = 1.0;
   segs.push_back(KinSegment(mc.epochs.back().kin, 0.0));
   if (b > 0)
   {
      t = a / b + (T - mc.tOpen);
      segs[0].activationRatePerSec = b;
      return;
   }
   t = T;
   segs[0].activationRatePerSec = mc.tOpen > 0 ? a / mc.tOpen : 0.0;
   if (mc.tOpen > 0)
   {
      segs.push_back(segs[0]);
      segs[1].tStart = mc.tOpen;
      segs[1].activationRatePerSec = 0.0;
   }
}

// ... its photons per dye in the exposure from clock t (rate: detected per second ON; clock rate r).
double BlinkPhotons(int mode, double rate, const std::vector<BlinkKineticsSegment>& segs, double t, double r,
                    double expSec)
{
   return r > 0 ? rate * ExpectedBlinkOnSeconds(mode, segs, t, t + r * expSec) / r : 0.0;
}

const char* PopulationName(int state)
{
   return state == ISC_STATE_ALWAYS_ON    ? "WideField dyes"
          : state == ISC_STATE_INITIAL_ON ? "initial ON"
          : state == ISC_STATE_BLINK      ? "blinks"
                                          : "pre state";
}

// The running image's unit splats (sign +1 or -1) in double, each pixel's
// term rounded to float first (JS splatRows / renderGaussian into a
// Float64Array: img += fround(sign x sum)).
void GaussianUnitInto(std::vector<double>& img, unsigned width, unsigned height, double xPx, double yPx,
                      double sigmaPx, double totalPhotons)
{
   if (totalPhotons == 0.0 || !(sigmaPx > 0.0))
      return;
   constexpr double kPi = 3.14159265358979323846;
   const int rad = static_cast<int>(std::ceil(3.0 * sigmaPx));
   const int cx = static_cast<int>(std::lround(xPx)), cy = static_cast<int>(std::lround(yPx));
   const double amplitude = totalPhotons / (2.0 * kPi * sigmaPx * sigmaPx);
   const double twoSigmaSq = 2.0 * sigmaPx * sigmaPx;
   const int yLo = std::max(0, cy - rad), yHi = std::min(static_cast<int>(height) - 1, cy + rad);
   const int xLo = std::max(0, cx - rad), xHi = std::min(static_cast<int>(width) - 1, cx + rad);
   for (int py = yLo; py <= yHi; ++py)
   {
      const double ddy = py - yPx;
      double* row = img.data() + static_cast<size_t>(py) * width;
      for (int px = xLo; px <= xHi; ++px)
      {
         const double ddx = px - xPx;
         row[px] += static_cast<double>(static_cast<float>(amplitude * std::exp(-(ddx * ddx + ddy * ddy) / twoSigmaSq)));
      }
   }
}

void SplatUnitInto(std::vector<double>& img, unsigned width, unsigned height, const PsfKernelCache& cache,
                   const SplatPlan& plan, double sign, int yLo = 0, int yHi = -1)
{
   if (yHi < 0)
      yHi = static_cast<int>(height);
   const int os = std::max(1, cache.oversampling);
   const int camRad = cache.halfWidthOversampled / os;
   const int off = os - 1, bw = cache.blockSumWidth, qw = bw / os;
   const SplatSetupResult& st = plan.st;
   const int NT = st.nTaps;
   const float* B = plan.B;
   const int dyLo = std::max(-camRad, yLo - st.y0), dyHi = std::min(camRad, yHi - 1 - st.y0);
   const int dxLo = std::max(-camRad, -st.x0), dxHi = std::min(camRad, static_cast<int>(width) - 1 - st.x0);
   for (int dy = dyLo; dy <= dyHi; ++dy)
   {
      const int r0 = st.by + dy * os + off;
      const int jLo = std::max(0, -r0), jHi = std::min(NT, bw - r0);
      double* rowOut = img.data() + static_cast<size_t>(st.y0 + dy) * width;
      for (int dx = dxLo; dx <= dxHi; ++dx)
      {
         const int c0 = st.bx + dx * os + off;
         const int iLo = std::max(0, -c0), iHi = std::min(NT, bw - c0);
         double sum = 0.0;
         for (int j = jLo; j < jHi; ++j)
         {
            double row = 0.0;
            if (B)
            {
               const float* brow = B + static_cast<size_t>(r0 + j) * bw;
               for (int i = iLo; i < iHi; ++i)
                  row += st.wx[i] * brow[c0 + i];
            }
            else
            {
               // The stack's polyphase layout (PsfKernelPlanes::SplatSums): the same numbers.
               const float* prow = plan.P + static_cast<size_t>(r0 + j) * os * qw;
               for (int i = iLo; i < iHi; ++i)
               {
                  const int c = c0 + i;
                  row += st.wx[i] * prow[static_cast<size_t>(c % os) * qw + c / os];
               }
            }
            sum += st.wy[j] * row;
         }
         rowOut[st.x0 + dx] += static_cast<double>(static_cast<float>(sign * sum));
      }
   }
}

// One unit-photon emitter (sign +1 or -1) into img at its plane (JS splatUnit).
void SplatUnit(std::vector<double>& img, unsigned W, unsigned H, const BlinkEvent& e, const Group& g, double zStage,
               double pixelNm, double sign, double dxPx = 0.0, double dyPx = 0.0)
{
   if (e.excite != 1.0)
   {
      sign *= e.excite;
      if (sign == 0.0)
         return;
   }
   const double xPx = e.xUm * 1000.0 / pixelNm + dxPx, yPx = e.yUm * 1000.0 / pixelNm + dyPx;
   if (!g.kernel.valid)
   {
      GaussianUnitInto(img, W, H, xPx, yPx, g.sigmaPx, sign);
      return;
   }
   SplatPlan plan;
   if (PlanSplat(g.kernel, g.kernel.NearestZIndex(e.zNm / 1000.0 - zStage), xPx, yPx, 1.0, g.kernel.interpMode, plan))
      SplatUnitInto(img, W, H, g.kernel, plan, sign);
}

std::string JsonEscape(const std::string& s)
{
   std::string o;
   for (char c : s)
   {
      if (c == '"' || c == '\\')
         o += '\\';
      o += c;
   }
   return o;
}

} // namespace

// The mean-field scenes' plane factor of a shaped excitation (JS widefield.js
// planeFactor): the factor a at the cell centre = min(F, F x the footprint at
// the plane centre (at least 0: a plane below the coverslip, dyes of a label
// offset, at z = 0's) x the plane's mean depth factor); the weights carry the
// clocks (photons per dye at a factor of 1).
struct ExcitePlaneFactor : PlaneLightFactor
{
   Excitation ex;
   ExcitationShares shares;
   double offX = 0, offY = 0;   // the beam's axis from the scene's (AnchorMeanField), um
   double pitchUm = 0;          // a beam set: the pattern's exact mean over the cell (0: at the cell's centre)
   bool cycleMean = false;      // a beam set: the cycle's mean light (Population::meanLight), not the state's
   float At(long, double z0, double z1, double x, double y) const override
   {
      if (ex.Clipped())
         return 0.0f;
      x += offX;
      y += offY;
      if (ex.Patterned())
         return static_cast<float>(cycleMean ? ex.MeanPlaneMean(x, y, z0, z1, shares)
                                             : ex.PlaneMean(x, y, z0, z1, pitchUm, shares));
      const double dm = ex.DepthMean(z0, z1, shares), zc = std::max(0.0, (z0 + z1) / 2);
      return static_cast<float>(std::min(ex.F(), ex.F() * ex.Lateral(x, y, zc) * dm));
   }
   // A state's pattern: the plane's parts once (Excitation::PreparePlaneMean; = At bit for bit). LatticeSIM3D's
   // cells took 2/3 of a live WideField frame (2026-11-11).
   void AtCells(long k, double z0, double z1, const double* x, const double* y, size_t n, float* out) const override
   {
      if (ex.Clipped() || !ex.Patterned() || cycleMean)
      {
         PlaneLightFactor::AtCells(k, z0, z1, x, y, n, out);
         return;
      }
      Excitation::PlaneMeanPrep prep;
      ex.PreparePlaneMean(z0, z1, pitchUm, shares, prep);
      for (size_t i = 0; i < n; ++i)
         out[i] = static_cast<float>(ex.PlaneMeanAt(x[i] + offX, y[i] + offY, prep));
   }
};

// The test specimen's chrome (specimen 4, its target unlabelled): per TetraSpeck component one mean-field image of the
// chrome's equivalent dyes (the core's ISC_DENSITY_TT_CHROME), the same every frame: the chrome neither blinks nor
// bleaches. Under a pattern that steps (SIM) one image per pattern state the movie's frames take, under the state's
// light (2026-11-30; it was the cycle mean, every frame alike). Its scenes are the movie cache's mean-field slots
// kTtSlot0 - (c x kPatternSlots + the state's slot).
struct TtMovie
{
   struct Comp
   {
      SlideComponent c;
      std::vector<std::vector<float>> imgs;   // per state (states[j]): detected photons per pixel per frame
   };
   std::vector<Comp> comps;
   std::vector<long> states;                  // -1: one image under the cycle mean (no stepping pattern)
   double sec = 0;
   long dyes = 0;
};
constexpr int kTtSlot0 = -1000;

// The pattern states' mean-field slots per population (MovieCache::meanField): a frame's slot by its pattern state,
// states beyond this many sharing (a phase drift: every frame its own state; a slot a state takes over rebuilds).
constexpr int kPatternSlots = 64;
// The slide's fringes kept per movie (SlideMovie::fringes; the least recently used beyond them made again on use).
constexpr size_t kSlideFringeStates = 32;

// ---- the fluorescence movie (JS fluorescence.js renderFluorescenceMovie) ----
struct FluorescenceMovie::Impl
{
   ScopeSpec spec;
   ScopeSetup S;
   MovieCache& cache;
   std::unique_lock<std::mutex> lock;
   std::vector<Group> groups;
   size_t eventCount = 0;                             // blinks of structures with a main group (2026-11-20: their
                                                      // list was a second copy of byGroup's, ~90 bytes a blink)
   std::vector<std::vector<BlinkEvent>> byGroup;
   std::vector<std::vector<std::vector<uint32_t>>> buckets;
   std::vector<Population> pops;
   bool anyBlinks = false;
   double imagerPerFrame = 0, bg = 0, fovArea = 0, zStage = 0;
   double windowArea = 0;   // the rows rendered (a window's; = fovArea without one)
   std::unique_ptr<FiducialMovie> fid;   // the beads (none: nullptr)
   std::unique_ptr<SlideMovie> slide;    // the fluorescent slide (none: nullptr)
   std::unique_ptr<TtMovie> tt;          // the test specimen's chrome (none: nullptr)
   // A shaped excitation (not Uniform): the factor of a dye state at (xUm,
   // yUm, zNm) in the FOV frame, the per-pixel background (empty: m.bg) and
   // its imager part's mean.
   bool shaped = false;
   double axisX = 0, axisY = 0;
   // The CSLM pinhole (cslm-pinhole-au > 0; spec/ALGORITHM.md "CSLM pinhole"): the scan's light kept here, S.excite the
   // setting's uniform light (a dye emits at the setting's rate: the scan's frame light reaches the camera through the
   // frame's sweep map instead, PinSweep, and its light at other heights through the pinhole kernels); the sweep map's
   // radius (um) and each group's pass.
   bool pinhole = false;
   std::shared_ptr<const BfpLight> pinLight;
   double pinSweepUm = 0;
   std::vector<PinholePass> pinPass;   // per group
   // The frame's sweep map on the camera pixels (ScanLight::SweepImageOf: 1 inside a whole scan, its share in a band).
   std::shared_ptr<const std::vector<float>> PinSweep(long f) const
   {
      std::vector<ScanRun> runs;
      double norm = 0;
      const ScanLight& sc = *pinLight->Scan();
      sc.FrameRuns(static_cast<long long>(S.frame0) + f, S.expSec, runs, norm);
      const double um = S.p.pixelSizeNm / 1000.0;
      return sc.SweepImageOf(pinSweepUm, runs, norm, -axisX, -axisY, um, static_cast<int>(S.W), static_cast<int>(S.H));
   }
   std::vector<float> bgMap;
   double imagerMean = 0;
   std::vector<double> exciteKey;
   double ExciteAt(const ExcitationShares& sh, double xUm, double yUm, double zNm) const
   {
      return S.excite.At(xUm - axisX, yUm - axisY, zNm / 1000.0 + S.q.zRefUm, sh);
   }
   // A structured pattern stepping with the frame (Excitation::Varies): each frame's state (the program's index, or
   // every frame its own under a phase drift), its Excitation (memoized per state) and the factor at a site in it.
   bool varies = false;
   // A ground truth's run that reads no image (Begin): no PSF kernel, mean-field scene or continuous light per frame.
   bool gtNoImages = false;
   // The photon arrivals' wavelengths of the light with no emitter: the background and free imager, the slide, the
   // beads (each a mix of its parts' detected spectra, weighted by their light).
   WavelengthSampler phBgColour, phSlideColour, phBeadColour;
   bool driftsPhase = false;
   long period = 1;
   std::map<long, std::shared_ptr<const Excitation>> excStates;
   long StateOf(long f) const
   {
      if (!varies)
         return 0;
      const long long fr = static_cast<long long>(S.frame0) + f;
      return driftsPhase ? f : static_cast<long>(((fr % period) + period) % period);
   }
   const Excitation& ExciteFor(long state)
   {
      if (!varies)
         return S.excite;
      auto it = excStates.find(state);
      if (it != excStates.end())
         return *it->second;
      auto ex = std::make_shared<Excitation>(S.excite);
      ex->SetFrame(driftsPhase ? static_cast<long long>(S.frame0) + state : static_cast<long long>(state));
      excStates[state] = ex;
      return *ex;
   }
   double ExciteAtFrame(long f, const ExcitationShares& sh, double xUm, double yUm, double zNm)
   {
      return ExciteFor(StateOf(f)).At(xUm - axisX, yUm - axisY, zNm / 1000.0 + S.q.zRefUm, sh);
   }
   double MeanExciteAt(const ExcitationShares& sh, double xUm, double yUm, double zNm) const
   {
      return S.excite.MeanAt(xUm - axisX, yUm - axisY, zNm / 1000.0 + S.q.zRefUm, sh);
   }
   // The slide's fringes in pattern state `state` (SlideFringes; spec/ALGORITHM.md "Structured illumination", the
   // slide): per geometry and fringe term, per pixel c = sum over heights of the term's amplitude (the line's share,
   // its decay, over the beams' incoherent sum at that height) x the PSF's OTF at the term's q and the height's
   // defocus x e^{i (kz z + phase)}, weighted by the pixel's mean light at the height (the geometry's nodes, linear
   // between them, on a fine height grid of min(0.1 um, the kernel's step)), over the mean light's sum. The fringe
   // envelope is taken as the mean light's (the beams' envelopes coincide on the axis).
   std::shared_ptr<const SlideFringes> SlideFringesFor(const SlideMovie& SM, long state)
   {
      auto out = std::make_shared<SlideFringes>();
      const double um = S.p.pixelSizeNm / 1000.0;
      out->pxUm = um;
      out->x0Um = -axisX;
      out->y0Um = -axisY;
      const Excitation& ex = ExciteFor(state);
      const size_t n = static_cast<size_t>(S.W) * S.H;
      out->geos.resize(SM.geos.size());
      for (size_t g = 0; g < SM.geos.size(); ++g)
      {
         const SlideMovie::Geometry& G = SM.geos[g];
         const double zTop = g < SM.zTop.size() ? SM.zTop[g] : 0.0;
         if (!(zTop > 0) || G.nodes < 1)
            continue;
         const PsfKernelCache* K = g < SM.kernels.size() && SM.kernels[g].valid ? &SM.kernels[g] : nullptr;
         const double dz = std::min(0.1, K && K->zStepNm > 0 ? K->zStepNm / 1000.0 : 0.1);
         const int nf = std::max(1, static_cast<int>(std::ceil(zTop / dz)));
         struct Term
         {
            double qx, qy, kz, decay, amp, phase;
         };
         std::vector<Term> terms;
         std::vector<double> dc(static_cast<size_t>(nf), 0.0);
         for (const ExcitationLine& l : G.shares)
         {
            const Pattern* p = ex.PatternOf(l.nm);
            if (!p)
               continue;
            for (const PatternTerm& t : p->terms)
            {
               if (t.j == t.l)
                  for (int k = 0; k < nf; ++k)
                  {
                     const double z = (k + 0.5) * zTop / nf;
                     dc[static_cast<size_t>(k)] += l.share * t.amp * (t.decayUm > 0 ? std::exp(-z / t.decayUm) : 1.0);
                  }
               else
                  terms.push_back({ t.qx, t.qy, t.kz, t.decayUm, l.share * t.amp, t.phase });
            }
         }
         if (terms.empty())
            continue;
         std::vector<std::shared_ptr<const std::vector<std::complex<double>>>> otfs(terms.size());
         const double sigmaUm = GaussianSigmaPx(g < SM.lambdaNm.size() ? SM.lambdaNm[g] : 600.0,
                                                ScopeSpecGet(spec, "na"), S.p.pixelSizeNm) * um;
         for (size_t t = 0; t < terms.size(); ++t)
            if (K)
               otfs[t] = SlideOtf(*K, terms[t].qx, terms[t].qy, S.p.pixelSizeNm);
         std::vector<std::vector<std::complex<double>>> H(terms.size(),
                                                          std::vector<std::complex<double>>(static_cast<size_t>(G.nodes), 0.0));
         std::vector<double> D(static_cast<size_t>(G.nodes), 0.0);
         for (int k = 0; k < nf; ++k)
         {
            const double z = (k + 0.5) * zTop / nf;
            int i0 = 0, i1 = 0;
            double f1 = 0.0;
            if (G.nodes > 1)
            {
               const double u = z / zTop * G.nodes - 0.5;
               i0 = std::min(G.nodes - 1, std::max(0, static_cast<int>(std::floor(u))));
               i1 = std::min(G.nodes - 1, i0 + 1);
               f1 = std::min(1.0, std::max(0.0, u - i0));
            }
            D[static_cast<size_t>(i0)] += 1.0 - f1;
            D[static_cast<size_t>(i1)] += f1;
            if (!(dc[static_cast<size_t>(k)] > 0))
               continue;
            const int pz = K ? K->NearestZIndex(z - S.q.zRefUm) : 0;
            for (size_t t = 0; t < terms.size(); ++t)
            {
               const Term& term = terms[t];
               const std::complex<double> otf =
                  K ? (*otfs[t])[static_cast<size_t>(pz)]
                    : std::complex<double>(std::exp(-0.5 * (term.qx * term.qx + term.qy * term.qy) * sigmaUm * sigmaUm), 0.0);
               const double amp = term.amp * (term.decay > 0 ? std::exp(-z / term.decay) : 1.0) / dc[static_cast<size_t>(k)];
               const std::complex<double> h = amp * otf * std::polar(1.0, term.kz * z + term.phase);
               H[t][static_cast<size_t>(i0)] += (1.0 - f1) * h;
               H[t][static_cast<size_t>(i1)] += f1 * h;
            }
         }
         std::vector<SlideFringes::Term>& outTerms = out->geos[g];
         outTerms.resize(terms.size());
         for (size_t t = 0; t < terms.size(); ++t)
         {
            outTerms[t].qx = terms[t].qx;
            outTerms[t].qy = terms[t].qy;
            outTerms[t].c.assign(n, std::complex<float>(0.0f, 0.0f));
         }
         ParallelFor(S.H, [&](unsigned y) {
            for (size_t i = static_cast<size_t>(y) * S.W, e = i + S.W; i < e; ++i)
            {
               double den = 0.0;
               for (int j = 0; j < G.nodes; ++j)
                  den += G.a[static_cast<size_t>(j) * n + i] * D[static_cast<size_t>(j)];
               if (!(den > 0))
                  continue;
               for (size_t t = 0; t < terms.size(); ++t)
               {
                  std::complex<double> num = 0.0;
                  for (int j = 0; j < G.nodes; ++j)
                     num += static_cast<double>(G.a[static_cast<size_t>(j) * n + i]) * H[t][static_cast<size_t>(j)];
                  outTerms[t].c[i] = static_cast<std::complex<float>>(num / den);
               }
            }
         });
      }
      return out;
   }
   // The pattern states the movie's frames take (distinct, in order of first use), and a population's mean-field
   // node of frame f.
   std::vector<long> PatternStates() const
   {
      std::vector<long> v;
      for (long f = 0; f < S.N; ++f)
      {
         const long st = StateOf(f);
         if (std::find(v.begin(), v.end(), st) == v.end())
            v.push_back(st);
      }
      if (v.empty())
         v.push_back(0);
      return v;
   }
   size_t NodeOf(const Population& p, long f) const
   {
      if (p.mf.size() <= 1)
         return 0;
      const long st = StateOf(f);
      for (size_t j = 0; j < p.mf.size(); ++j)
         if (p.mf[j].patternState == st)
            return j;
      return 0;
   }
   // The background map of frame f: the excitation's (a varying pattern: the imager part, and the flat background x
   // the frame's pattern on the coverslip, memoized per state).
   std::vector<float> bgIm;
   std::map<long, std::vector<float>> bgStates;
   const std::vector<float>& BgMapFor(long f)
   {
      if (!varies || bgMap.empty())
         return bgMap;
      const long st = StateOf(f);
      auto it = bgStates.find(st);
      if (it != bgStates.end())
         return it->second;
      if (bgStates.size() > static_cast<size_t>(kPatternSlots) + 64)
         bgStates.clear();
      const Excitation& ex = ExciteFor(st);
      const double um = S.p.pixelSizeNm / 1000.0;
      const ExcitationShares sh = { { ex.Spec().lambdaRefNm, 1.0 } };
      std::vector<float>& out = bgStates[st];
      out.resize(bgMap.size());
      // Rows on threads (each its own slot; the same values): a CSLM frame's light is a sum over its sweeps per pixel.
      ParallelFor(S.H, [&](unsigned y) {
         for (unsigned x = 0; x < S.W; ++x)
         {
            const size_t k = static_cast<size_t>(y) * S.W + x;
            out[k] = static_cast<float>(bgIm[k] + S.p.backgroundPhotons * ex.At(x * um - axisX, y * um - axisY, 0.0, sh));
         }
      });
      return out;
   }
   std::chrono::steady_clock::time_point t0;
   double setupSec = 0;
   bool gpuMode = false;
   PlaneAccelerator* accel = nullptr;
   // The clock map (Begin): a host's (its light history and this movie's light) or, under a shaped beam without one,
   // the movie's own (the past start-sec under the movie's light, then the movie); every blink and per-dye window on
   // its own dye's clock (isc_events_in_map, isc_continuous_in_map), the mean-field populations per weight entry
   // (MapEntries; mapped). None: start-sec everywhere.
   std::shared_ptr<const ClockMapView> map;
   bool mapped = false;
   // A structure whose clock is the same everywhere (no map, or the map's GLOBAL: DNA-PAINT, a target no light excites).
   bool GlobalClock(int s) const { return !mapped || map->s[static_cast<size_t>(s)].mode == ISC_CLOCK_GLOBAL; }
   bool carry = false;                // CarryRunningImages
   bool anchor = false;               // AnchorMeanField
   // The mean-field nodes (population, node) whose scene images are pending (GPU mode).
   std::vector<std::pair<Population*, size_t>> sceneQueue;
   Impl() : cache(SharedMovieCache()), lock(cache.mutex, std::defer_lock) {}

   bool IsMeanField(const Population& p, long f) const
   {
      const double P = p.surveyed ? p.meanSurvival * std::exp(-p.surveyRate * ((f + 0.5) * S.expSec))
                                  : std::exp(-p.lambda * (S.t0Sec + (f + 0.5) * S.expSec));
      return p.nSlab * P / fovArea > S.meanFieldDensityPerUm2 || p.nZLit * P > S.meanFieldMaxEmitters;
   }
   bool BuildMeanField(Population& p, std::string& err);
   bool BuildMeanFieldNode(Population& p, size_t ni, std::string& err);
   bool BuildTestTarget(std::string& err);
   // The binned blink regime (spec/ALGORITHM.md "Blink render regimes"): main
   // group gi's frame f renders binned when its ON emitters (overlap-weighted:
   // what the splat would draw) per um^2 of the FOV, or in all, pass the
   // thresholds -- the splat costs per emitter, the binned FFT per FOV area.
   bool BinnedFrame(size_t gi, long f) const
   {
      if (!groups[gi].binned.Valid())
         return false;
      double nOn = 0.0;
      for (uint32_t i : buckets[gi][static_cast<size_t>(f)])
      {
         const BlinkEvent& e = byGroup[gi][i];
         const double ov = std::min(static_cast<double>(f + 1), e.tEnd) - std::max(static_cast<double>(f), e.tStart);
         if (ov > 0.0)
            nOn += std::min(ov, 1.0);
      }
      // (a window: its own events per its area, the emitter cap scaled to its share of the sensor -- the one switch a
      // window decides for itself, docs/dev/LARGE_RECORDS.md; no window: windowArea = fovArea)
      return nOn / windowArea > S.blinkBinnedDensityPerUm2 || nOn > S.blinkBinnedMaxEmitters * (windowArea / fovArea);
   }
   // Main group gi's blinks of frame f are splatted one by one (neither
   // binned nor mean-field).
   bool SplatFrame(size_t gi, long f) const
   {
      const Group& g = groups[gi];
      return !(!g.mfFrame.empty() && g.mfFrame[static_cast<size_t>(f)]) && !BinnedFrame(gi, f);
   }
   // A structure's blink kinetics on start-sec's clock (no map): the label's, from 0.
   void LabelSegments(int structure, std::vector<BlinkKineticsSegment>& out) const
   {
      out.assign(1, KinSegment(&S.labels[static_cast<size_t>(structure)].label[ISC_LABEL_ACTIVATION_RATE], 0.0));
   }
   // A host's map over a population: the share of its dyes the light reaches, their survival and decay (Survey).
   void Survey(Population& p, double zMin, double zMax);
   // A weighted blink population's photons per dye in frame f, per weight entry its dye cells read (p.used; the
   // others 0), in chunks on the pool (consecutive entries with the same clock share the value).
   void BlinkWeights(const Population& p, long f, std::vector<float>& wb) const
   {
      const MapEntries& E = *p.ent;
      const MapClock& mc = map->s[static_cast<size_t>(p.structure)];
      const size_t n = E.Count();
      wb.assign(n, 0.0f);
      constexpr size_t kChunk = 2048;
      const bool all = p.used.size() != n;
      ParallelFor(static_cast<unsigned>((n + kChunk - 1) / kChunk), [&](unsigned c) {
         std::vector<BlinkKineticsSegment> segs;
         double la = std::numeric_limits<double>::quiet_NaN(), lb = la;
         const double* lbd = nullptr;
         float lv = 0.0f;
         for (size_t i = c * kChunk, e = std::min(n, i + kChunk); i < e; ++i)
         {
            if (!all && !p.used[i])
               continue;
            const double* bd = E.Bounds(i);
            if (!(E.a[i] == la && E.b[i] == lb && (!bd || std::equal(bd, bd + E.nBounds, lbd))))
            {
               double t = 0, r = 0;
               BlinkClockAt(mc, E.a[i], E.b[i], bd, S.t0Sec, t, r, segs);
               lv = static_cast<float>(BlinkPhotons(p.mode, p.rate, segs, t + r * (f * S.expSec), r, S.expSec));
               la = E.a[i];
               lb = E.b[i];
               lbd = bd;
            }
            wb[i] = lv;
         }
      });
   }
   // ... and its frame f at stage z into img (+=): the scene refocused if z
   // moved, rendered with the frame's weights.
   void BlinkWeightedFrame(Population& p, long f, double z, std::vector<float>& img, std::vector<float>* img2 = nullptr)
   {
      if (p.mf.empty())
         return;
      MeanFieldNode& nd = p.mf[NodeOf(p, f)];
      if (z != nd.sceneZ)
      {
         PlaneConvolutionSpec ws = nd.ws;
         ws.focusWorldUm = ws.slabCentreUm = S.q.zRefUm + z;
         const double um = S.p.pixelSizeNm / 1000.0;
         const FlatIllumination ill(S.W * um + 2 * ws.marginUm, S.H * um + 2 * ws.marginUm);
         std::string err;
         nd.slot->scene.SetDeferImages(false);
         if (!nd.slot->scene.Update(cache.source, ill, ws, *nd.slot->psf, err))
            return;
         nd.sceneZ = z;
         nd.slot->scene.UsedWeights(p.used);   // (the slab moved with the focus)
      }
      std::vector<float> wb, frame(static_cast<size_t>(S.W) * S.H, 0.0f);
      BlinkWeights(p, f, wb);
      if (nd.shifted)
         nd.slot->scene.RenderFrameShifted(wb, nd.shiftX, nd.shiftY, frame);
      else
         nd.slot->scene.RenderFrame(wb, frame);
      for (size_t i = 0; i < img.size(); ++i)
         img[i] += frame[i];
      if (img2)
         for (size_t i = 0; i < img2->size(); ++i)
            (*img2)[i] += frame[i];
   }
   // A weighted rate population with rates (its decay not the same everywhere): its frame f at stage z into img (+=),
   // each entry f exposures later at its own decay rate (wb0 exp(-rate f exposure)), from the scene's basis (refocused
   // if z moved).
   void RateWeightedFrame(Population& p, long f, double z, std::vector<float>& img, std::vector<float>* img2 = nullptr)
   {
      if (p.mf.empty() || !p.rates || p.rates->size() != p.wb0.size())
         return;
      MeanFieldNode& nd = p.mf[NodeOf(p, f)];
      if (f == 0 && z == nd.sceneZ)
      {
         for (size_t i = 0; i < img.size(); ++i)
            img[i] += nd.image[i];
         if (img2)
            for (size_t i = 0; i < img2->size(); ++i)
               (*img2)[i] += nd.image[i];
         return;
      }
      const auto tR = TimingClock::now();
      if (z != nd.sceneZ)
      {
         PlaneConvolutionSpec ws = nd.ws;
         ws.focusWorldUm = ws.slabCentreUm = S.q.zRefUm + z;
         const double um = S.p.pixelSizeNm / 1000.0;
         const FlatIllumination ill(S.W * um + 2 * ws.marginUm, S.H * um + 2 * ws.marginUm);
         std::string err;
         nd.slot->scene.SetDeferImages(false);
         if (!nd.slot->scene.Update(cache.source, ill, ws, *nd.slot->psf, err))
            return;
         nd.sceneZ = z;
      }
      const std::vector<float>& rate = *p.rates;
      const double k = f * S.expSec;
      std::vector<float> frame(static_cast<size_t>(S.W) * S.H, 0.0f);
      // (The basis' coefficients at the decay, without a pass over the weights; else the weights.)
      if (!(nd.anchored && nd.slot->scene.RenderDecayed(nd.anchor, k, nd.shifted, nd.shiftX, nd.shiftY, frame)))
      {
         std::vector<float> wb(p.wb0.size());
         for (size_t i = 0; i < wb.size(); ++i)
            wb[i] = p.wb0[i] == 0.0f || k == 0.0 ? p.wb0[i] : static_cast<float>(p.wb0[i] * std::exp(-k * rate[i]));
         if (nd.shifted)
            nd.slot->scene.RenderFrameShifted(wb, nd.shiftX, nd.shiftY, frame);
         else if (nd.perFrame)
            nd.slot->scene.RenderExact(wb, frame);
         else
            nd.slot->scene.RenderFrame(wb, frame);
      }
      for (size_t i = 0; i < img.size(); ++i)
         img[i] += frame[i];
      if (img2)
         for (size_t i = 0; i < img2->size(); ++i)
            (*img2)[i] += frame[i];
      TimingLog("fl.mean-field-rate-frame", TimingSince(tR));
   }
   void TakeImage(Population& p, size_t j);
   // Weighted (clock) mean-field: frame 0's photons of the scene's grid (node j's).
   void WeightedImage(Population& p, size_t j, std::vector<float>& img);
   // The mean-field image at another stage z (refocused scene; cached).
   const std::vector<float>& ImageAt(Population& p, size_t j, double z);
   // An unweighted population's photons per dye in frame f (a blink population: on its clock at the FOV centre).
   double FramePhotons(const Population& p, long f) const;
   void AdvanceAcc(Population& p, long f, double z, double dxPx = 0.0, double dyPx = 0.0);
   // Drift: the mean-field image of frame f (stage z, drift d) into img (+=):
   // the scene's images at the two focus-grid foci around z - dz, their
   // spectra interpolated and shifted by d (photons per (photon per dye); a
   // weighted population: frame 0's photons, with rates each entry decayed to
   // frame f on the bleach basis -- every focus's images anchored alike).
   void DriftMeanField(Population& p, size_t j, long f, double z, const DriftNm& d, std::vector<float>& img);
   // Its parts' seconds over a movie (phases fl.drift.weights / .images / .coefficients / .shift).
   double driftSecWeights = 0, driftSecImages = 0, driftSecCoef = 0, driftSecShift = 0;
   DriftFocusGrid driftGrid;
};

FluorescenceMovie::FluorescenceMovie() : impl_(new Impl) {}
void FluorescenceMovie::CarryRunningImages(bool on)
{
   impl_->carry = on;
}
void FluorescenceMovie::AnchorMeanField(bool on)
{
   impl_->anchor = on;
}
FluorescenceMovie::~FluorescenceMovie() = default;

// A host's map spans the query and this margin (um; the mean-field scenes' tiles, an anchored scene up to
// kMeanFieldAnchorUm off).
constexpr double kMapMarginUm = 2.0;
// A population whose expected dyes still in their state (Survey: initial ON, pre state, unbleached) are fewer is not
// queried for windows: about one frame in 10^4 at most would miss one such dye.
constexpr double kWindowAliveMin = 1e-4;
// A rate population's bleach basis holds this long (s) before it is rebuilt (its Chebyshev terms,
// PlaneConvolution::SetWeightRates: few under a slow bleach; every term is an image to make at each refocus).
constexpr double kBasisSpanSec = 4.0;
// A live frame of a stepping pattern's state (MeanFieldNode::progressive): its basis and its map entries' window hold
// this long (2026-11-11). Each state's next basis is made a part per frame ahead of its window (RenderFrameProgressive,
// PrepareNext), so a longer window is fewer parts to make; at 4 s, under a map that changes with height, the 9 states
// were making their next bases all the time (SIM2D WideField 256 px, native one thread: 700 ms a frame against 270 ms
// before), at 20 s 112 ms (steady 40 ms), at 40 s fewer still but its bands, judged over 80 s, moved the frames by
// 0.3 % rms from the 4 s ones (20 s: within the bands' 1 %).
constexpr double kLiveStateSpanSec = 20.0;
// ... and holds its frames to this fraction of the weights (PlaneConvolution::SetBasisTolerance; 2026-11-29, the user's
// choice: 0.01 % instead of 0.0001 %, 5 Chebyshev images per state and window instead of 7 at tau ~1.4 -- the images
// a live SIM view keeps making, ~60 of every 100 frames).
constexpr double kLiveStateBasisTol = 1e-4;
// Under TIRF a mean-field dye plane is at most the light's decay depth / this thick (BuildMeanFieldNode).
constexpr double kTirfPlanesPerDecay = 6.0;
// A stepping pattern's state scene makes no bleach basis for a movie that draws it in fewer frames than this (each such
// frame one image at its own weights, PlaneConvolution::RenderExact): a basis is ~12 images (the Chebyshev terms of a
// 4 s span; 2026-11-03: a 20-frame SIM2D Record of a WideField label made 9 of them, 108 images of 149 plane FFTs
// each, 20 s in the viewer's worker, where its 20 frames need 20 images).
constexpr long kStateBasisImages = 12;
// The pivot's index in Impl::exciteKey (the plane factor's key zeroes it for a beam that is not tilted).
constexpr size_t kExciteKeyPivot = 7;
// MapEntries' height bands: adjacent dye planes share a band while their photons per dye (the weights) differ by at
// most kMapBandTol of the largest, in the movie's first, middle and last frames of the span the bands hold for, judged
// on a raster of about kMapRasterUm; at most kMapBands bands (the tolerance doubled until they fit).
constexpr double kMapBandTol = 0.01;
constexpr size_t kMapBands = 64;
constexpr double kMapRasterUm = 1.0;
// Survey: a raster of this pitch (um) over the query at this many heights.
constexpr double kSurveyStepUm = 1.0;
constexpr int kSurveyHeights = 4;

// A movie's own light (no host): a Flat beam's field stop grown to its map's box and 1 um more (no dye or mean-field
// tile of the movie is beyond it).
static void GrowFieldStop(LightState& light, double x0, double y0, double x1, double y1)
{
   for (LightPose& p : light.poses)
   {
      p.x0 = std::min(p.x0, x0 - 1.0);
      p.y0 = std::min(p.y0, y0 - 1.0);
      p.x1 = std::max(p.x1, x1 + 1.0);
      p.y1 = std::max(p.y1, y1 + 1.0);
   }
}

// The node spacing of structure st's map: its finest grid's (kLightTileUm without grids).
static double MapLatticeUm(const ClockMapView& m, int st)
{
   const MapClock& mc = m.s[static_cast<size_t>(st)];
   double h = kLightTileUm;
   auto scan = [&](const MapField& f) {
      for (const MapTerm& t : f)
         if (t.grid >= 0)
            h = std::min(h, m.grids[static_cast<size_t>(t.grid)].h);
   };
   scan(mc.total);
   scan(mc.rate);
   scan(mc.bleachTotal);
   scan(mc.bleachRate);
   for (const MapField& f : mc.bound)
      scan(f);
   for (const MapStep& q : mc.steps)
      scan(q.field);
   return h;
}

// A population's weight entries under map m on its scene's grid gr (MapEntries; memoized in the slot per map, grid and
// population): on the structure's map lattice over the grid and one node beyond (slot.cellMap, per grid and lattice:
// each grid cell's stencil between them) and, when the map changes with height, the dye planes' heights in bands.
static std::shared_ptr<const MapEntries> MapEntriesFor(const ClockMapView& m, const Population& p,
                                                       const DensityGridSpec& gr, MeanFieldSlot& slot, double t0Sec,
                                                       double spanSec, double expSec, MovieCache* shared = nullptr,
                                                       bool store = true)
{
   const double T = MapLatticeUm(m, p.structure);
   auto X = [&](unsigned i) { return gr.x0Um + (i + 0.5) * gr.pitchUm; };
   auto Y = [&](unsigned jy) { return gr.y0Um + (jy + 0.5) * gr.pitchUm; };
   long tx0 = 0, ty0 = 0;
   size_t ntx = 0, nty = 0;
   if (gr.nx && gr.ny)
   {
      tx0 = static_cast<long>(std::floor(X(0) / T)) - 1;
      ty0 = static_cast<long>(std::floor(Y(0) / T)) - 1;
      ntx = static_cast<size_t>(static_cast<long>(std::floor(X(gr.nx - 1) / T)) - tx0 + 2);
      nty = static_cast<size_t>(static_cast<long>(std::floor(Y(gr.ny - 1) / T)) - ty0 + 2);
   }
   const std::vector<double> geom = { gr.x0Um, gr.y0Um, gr.pitchUm, static_cast<double>(gr.nx),
                                      static_cast<double>(gr.ny), T, static_cast<double>(tx0), static_cast<double>(ty0) };
   if (geom != slot.tileGeom || !slot.cellMap)
   {
      // A cell's tile (the one it lies in) and its stencil: the nodes below and left of it.
      std::vector<uint32_t> txOf(gr.nx), tyOf(gr.ny), sxOf(gr.nx), syOf(gr.ny);
      std::vector<float> fxOf(gr.nx), fyOf(gr.ny);
      auto axis = [&](double v, long t0, uint32_t& tile, uint32_t& lo, float& f) {
         tile = static_cast<uint32_t>(static_cast<long>(std::floor(v / T)) - t0);
         const double u = v / T - 0.5 - static_cast<double>(t0);
         const double fl = std::floor(u);
         lo = static_cast<uint32_t>(static_cast<long>(fl));
         f = static_cast<float>(u - fl);
      };
      for (unsigned i = 0; i < gr.nx; ++i)
         axis(X(i), tx0, txOf[i], sxOf[i], fxOf[i]);
      for (unsigned jy = 0; jy < gr.ny; ++jy)
         axis(Y(jy), ty0, tyOf[jy], syOf[jy], fyOf[jy]);
      auto wm = std::make_shared<BleachWeightMap>();
      const size_t nc = static_cast<size_t>(gr.nx) * gr.ny;
      wm->count = ntx * nty;
      wm->nx = ntx;
      wm->tile.resize(nc);
      wm->corner.resize(nc);
      wm->fx.resize(nc);
      wm->fy.resize(nc);
      for (unsigned jy = 0; jy < gr.ny; ++jy)
         for (unsigned i = 0; i < gr.nx; ++i)
         {
            const size_t c = static_cast<size_t>(gr.nx) * jy + i;
            wm->tile[c] = static_cast<uint32_t>(tyOf[jy] * ntx + txOf[i]);
            const bool in = sxOf[i] + 1 < ntx && syOf[jy] + 1 < nty;
            wm->corner[c] = in ? static_cast<uint32_t>(syOf[jy] * ntx + sxOf[i]) : BleachWeightMap::kNone;
            wm->fx[c] = fxOf[i];
            wm->fy[c] = fyOf[jy];
         }
      slot.cellMap = wm;
      slot.tileGeom = geom;
      slot.ent.reset();
   }
   const int st = p.structure;
   const bool blink = p.state == ISC_STATE_BLINK;
   const double dz = gr.zPlaneUm;
   const bool zDep = MapZDependent(m, st) && dz > 0 && ntx && nty;
   // The bands hold for [Tq, Tq + 2 span], Tq the movie's start on a grid of the span (a host's next movies share them
   // while their start is below Tq + span).
   const double Tq = zDep && spanSec > 0 ? std::floor(t0Sec / spanSec) * spanSec : 0.0;
   std::vector<double> key = geom;
   key.insert(key.end(), { static_cast<double>(m.serial), gr.zMinUm, gr.zMaxUm, gr.zPlaneUm, static_cast<double>(st),
                           static_cast<double>(p.state), Tq, zDep ? spanSec : 0.0, zDep ? expSec : 0.0 });
   key.insert(key.end(), p.lam.begin(), p.lam.end());
   if (slot.ent && key == slot.entKey)
   {
      TimingLog("fl.mean-field-entries-reused", 0.0);
      return slot.ent;
   }
   if (shared)
      for (auto& kv : shared->sharedEntries)
         if (kv.first == key)
         {
            TimingLog("fl.mean-field-entries-shared", 0.0);
            if (store)
            {
               slot.entKey = key;
               slot.ent = kv.second;
            }
            return kv.second;
         }
   const auto t0 = TimingClock::now();
   auto E = std::make_shared<MapEntries>();
   E->zDep = zDep;
   E->tqSec = Tq;
   E->ntx = ntx;
   E->nty = nty;
   const MapClock& mc = m.s[static_cast<size_t>(st)];
   E->nBounds = mc.mode == ISC_CLOCK_DOSE ? mc.bound.size() : 0;
   auto tileX = [&](size_t tx) { return (static_cast<double>(tx0 + static_cast<long>(tx)) + 0.5) * T; };
   auto tileY = [&](size_t ty) { return (static_cast<double>(ty0 + static_cast<long>(ty)) + 0.5) * T; };
   // The bands: the grid's dye planes (centres (k + 1/2) dz, within the map's heights), merged.
   std::vector<double> bandZ;
   if (zDep)
   {
      const long k0 = static_cast<long>(std::floor(std::max(gr.zMinUm, -2.0) / dz));
      const long k1 = static_cast<long>(std::floor(std::min(gr.zMaxUm, 20.0) / dz));
      std::vector<std::pair<double, double>> pts;
      const size_t step = std::max<size_t>(1, static_cast<size_t>(std::lround(kMapRasterUm / T)));
      for (size_t ty = 0; ty < nty; ty += step)
         for (size_t tx = 0; tx < ntx; tx += step)
            pts.push_back({ tileX(tx), tileY(ty) });
      const size_t np = pts.size(), nk = k1 >= k0 ? static_cast<size_t>(k1 - k0 + 1) : 0;
      constexpr size_t kTimes = 3;
      const double Ts[kTimes] = { Tq, Tq + spanSec, Tq + 2 * spanSec };
      std::vector<double> V(nk * np * kTimes);
      ParallelFor(static_cast<unsigned>(nk), [&](unsigned kk) {
         std::vector<double> bd(mc.bound.size());
         std::vector<BlinkKineticsSegment> segs;
         const double z = (static_cast<double>(k0 + static_cast<long>(kk)) + 0.5) * dz;
         const MapClock atZ = m.SliceAt(st, z);   // (the terms that count at this height)
         for (size_t i = 0; i < np; ++i)
         {
            double A = 0, B = 0;
            ClockPairAt(m, atZ, blink, pts[i].first, pts[i].second, z, A, B, bd.data());
            for (size_t t = 0; t < kTimes; ++t)
            {
               double v = 0;
               if (blink)
               {
                  double tc = 0, r = 0;
                  BlinkClockAt(mc, A, B, bd.data(), Ts[t], tc, r, segs);
                  v = BlinkPhotons(p.mode, p.rate, segs, tc, r, expSec);
               }
               else
                  v = PopulationPhotons(mc, p.lam, p.rate, A, B, bd.data(), Ts[t], expSec);
               V[(kk * np + i) * kTimes + t] = v;
            }
         }
      });
      double vMax = 0.0;
      for (double v : V)
         vMax = std::max(vMax, std::fabs(v));
      for (double tol = kMapBandTol; nk; tol *= 2)
      {
         std::vector<size_t> starts(1, 0);
         size_t s0 = 0;
         for (size_t k = 1; k < nk; ++k)
         {
            bool fits = true;
            for (size_t i = 0; i < np * kTimes && fits; ++i)
               fits = std::fabs(V[k * np * kTimes + i] - V[s0 * np * kTimes + i]) <= tol * vMax;
            if (!fits)
            {
               starts.push_back(k);
               s0 = k;
            }
         }
         if (starts.size() > kMapBands)
            continue;
         for (size_t j = 0; j < starts.size(); ++j)
         {
            const size_t ks = starts[j], ke = j + 1 < starts.size() ? starts[j + 1] - 1 : nk - 1;
            if (j > 0)
               E->edges.push_back(static_cast<double>(k0 + static_cast<long>(ks)) * dz);
            bandZ.push_back((static_cast<double>(k0 + static_cast<long>((ks + ke) / 2)) + 0.5) * dz);
         }
         break;
      }
   }
   if (bandZ.empty())
      bandZ.push_back(0.0);   // (any height: the same everywhere)
   E->nb = bandZ.size();
   const size_t nt = ntx * nty, n = nt * E->nb;
   E->a.resize(n);
   E->b.resize(n);
   E->bounds.resize(n * E->nBounds);
   ParallelFor(static_cast<unsigned>(E->nb * nty), [&](unsigned row) {
      const size_t band = row / nty, ty = row % nty;
      std::vector<double> bd(mc.bound.size());
      const MapClock atZ = m.SliceAt(st, bandZ[band]);
      if (atZ.mode == ISC_CLOCK_DOSE)
      {
         // A DOSE clock's pair and bounds are fields read at the row's places: a row at a time (EvalRow: ClockPairAt's
         // numbers).
         thread_local std::vector<double> xs, row;
         xs.resize(ntx);
         row.resize(ntx);
         for (size_t tx = 0; tx < ntx; ++tx)
            xs[tx] = tileX(tx);
         const size_t i0 = band * nt + ty * ntx;
         const double y = tileY(ty), z = bandZ[band];
         m.EvalRow(atZ.total, xs.data(), ntx, y, z, atZ.totalC, E->a.data() + i0);
         m.EvalRow(atZ.rate, xs.data(), ntx, y, z, atZ.rateC, E->b.data() + i0);
         for (size_t e = 0; e < E->nBounds; ++e)
         {
            m.EvalRow(atZ.bound[e], xs.data(), ntx, y, z, 0.0, row.data());
            for (size_t tx = 0; tx < ntx; ++tx)
               E->bounds[(i0 + tx) * E->nBounds + e] = row[tx];
         }
         return;
      }
      for (size_t tx = 0; tx < ntx; ++tx)
      {
         const size_t i = band * nt + ty * ntx + tx;
         ClockPairAt(m, atZ, blink, tileX(tx), tileY(ty), bandZ[band], E->a[i], E->b[i], bd.data());
         std::copy(bd.begin(), bd.begin() + static_cast<long>(E->nBounds), E->bounds.begin() + static_cast<long>(i * E->nBounds));
      }
   });
   // A rate population's decay per entry: one number, or the rates (the scene's basis by rate).
   if (!blink && n)
   {
      auto r = std::make_shared<std::vector<float>>(n);
      const double h0 = PopulationDecay(mc, p.lam, E->b[0]);
      std::atomic<bool> differs{ false };
      constexpr size_t kRun = 1 << 14;
      ParallelFor(static_cast<unsigned>((n + kRun - 1) / kRun), [&](unsigned c) {
         bool d = false;
         const size_t i1 = std::min(n, (static_cast<size_t>(c) + 1) * kRun);
         for (size_t i = static_cast<size_t>(c) * kRun; i < i1; ++i)
         {
            const double h = PopulationDecay(mc, p.lam, E->b[i]);
            (*r)[i] = static_cast<float>(h);
            d = d || h != h0;
         }
         if (d)
            differs.store(true, std::memory_order_relaxed);
      });
      const bool equal = !differs.load();
      E->decay0 = h0;
      if (!equal)
         E->rates = r;
   }
   char b[96];
   std::snprintf(b, sizeof b, "%zu entries, %zu bands, map %llu", n, E->nb, static_cast<unsigned long long>(m.serial));
   TimingLog("fl.mean-field-entries", TimingSince(t0), b);
   if (shared)
   {
      constexpr size_t kSharedEntries = 4;
      shared->sharedEntries.emplace_back(key, E);
      if (shared->sharedEntries.size() > kSharedEntries)
         shared->sharedEntries.erase(shared->sharedEntries.begin());
   }
   if (store)
   {
      slot.entKey.swap(key);
      slot.ent = E;
   }
   return E;
}

// A host's map over a population (2026-10-15; the mean-field switch and the windows query): on a kSurveyStepUm raster
// of the query at its dyes' heights (kSurveyHeights quantiles of the structure's dye heights there; one height when the
// map does not change with it), the share of the places the light reaches now (a shaped beam's factor above 0, and a
// DOSE clock's rate), their mean survival at frame 0, and the decay rate averaged with the survival as its weight. The
// places' clock pairs are kept per map and query (MovieCache::surveys): a live frame computes the survivals only.
void FluorescenceMovie::Impl::Survey(Population& p, double zMin, double zMax)
{
   const auto tSurvey = TimingClock::now();
   const ClockMapView& mp = *map;
   const int st = p.structure;
   const MapClock& mc = mp.s[static_cast<size_t>(st)];
   const Group& g = groups[p.group];
   std::vector<double> zs;
   // (a window: the whole sensor's raster, so it switches as the whole movie does; positions in the window's frame)
   const SampleQuery& Q = S.qWhole;
   if (MapZDependent(mp, st))
      cache.SlabQuantilesKept(Q.x0Um, Q.y0Um, Q.x1Um, Q.y1Um, zMin, zMax, st, kSurveyHeights, zs);
   TimingLog("fl.survey.heights", TimingSince(tSurvey));
   if (zs.empty())
      zs.push_back(S.q.zCullCentreUm);
   std::vector<double> key = { static_cast<double>(mp.serial), Q.x0Um, Q.y0Um, Q.x1Um, Q.y1Um, S.q.originXUm,
                               S.q.originYUm, static_cast<double>(st), static_cast<double>(p.state), shaped ? 1.0 : 0.0 };
   key.insert(key.end(), zs.begin(), zs.end());
   if (shaped)
   {
      // (Not the focus, nor the pivot of a beam that is not tilted: the plane factor's key.)
      std::vector<double> ek(exciteKey.begin(), exciteKey.end() - 1);
      if (!S.excite.Tilted())
         ek[kExciteKeyPivot] = 0.0;
      key.insert(key.end(), ek.begin(), ek.end());
      // (The lit test reads the first frame's pattern state: not in exciteKey without a phase drift.)
      key.push_back(static_cast<double>(StateOf(0)));
      for (const ExcitationLine& l : g.shares)
      {
         key.push_back(l.nm);
         key.push_back(l.share);
      }
   }
   MovieCache::SurveyPoints& sp = cache.surveys[st * 4 + p.state];
   const size_t nb = mc.mode == ISC_CLOCK_DOSE ? mc.bound.size() : 0;
   if (sp.key != key)
   {
      sp = MovieCache::SurveyPoints();
      // The places in raster order, each one's light and clock pair on all cores (2026-11-29: ~10 ms of a live
      // focus step at 128 px, one by one), then kept in that order: the same points and sums.
      std::vector<double> xs, ys;
      for (double y = Q.y0Um + kSurveyStepUm / 2; y < Q.y1Um; y += kSurveyStepUm)
         for (double x = Q.x0Um + kSurveyStepUm / 2; x < Q.x1Um; x += kSurveyStepUm)
         {
            xs.push_back(x);
            ys.push_back(y);
         }
      const size_t nz = zs.size(), np = xs.size() * nz, nbAll = mc.bound.size();
      std::vector<char> keep(np, 0);
      std::vector<double> pa(np), pb(np), pbd(np * nb);
      constexpr size_t kRun = 256;
      ParallelFor(static_cast<unsigned>((np + kRun - 1) / kRun), [&](unsigned c) {
         std::vector<double> bd(nbAll);
         const size_t i1 = std::min(np, (static_cast<size_t>(c) + 1) * kRun);
         for (size_t i = static_cast<size_t>(c) * kRun; i < i1; ++i)
         {
            const double x = xs[i / nz], y = ys[i / nz], z = zs[i % nz];
            if (shaped && !(ExciteAt(g.shares, x - S.q.originXUm, y - S.q.originYUm, (z - S.q.zRefUm) * 1000.0) > 0))
               continue;
            double a = 0, b = 0;
            ClockPairAt(mp, st, false, x, y, z, a, b, bd.data());
            if (mc.mode == ISC_CLOCK_DOSE && !(b > 0))
               continue;
            keep[i] = 1;
            pa[i] = a;
            pb[i] = b;
            std::copy(bd.begin(), bd.begin() + static_cast<long>(nb), pbd.begin() + static_cast<long>(i * nb));
         }
      });
      sp.n = static_cast<long>(np);
      for (size_t i = 0; i < np; ++i)
         if (keep[i])
         {
            sp.a.push_back(pa[i]);
            sp.b.push_back(pb[i]);
            sp.bounds.insert(sp.bounds.end(), pbd.begin() + static_cast<long>(i * nb), pbd.begin() + static_cast<long>((i + 1) * nb));
         }
      sp.key.swap(key);
   }
   double sumS = 0, sumSH = 0;
   const size_t lit = sp.a.size();
   {
      // (Each place's survival on all cores, summed in order.)
      std::vector<double> sv(lit), sh(lit);
      constexpr size_t kRun = 1024;
      ParallelFor(static_cast<unsigned>((lit + kRun - 1) / kRun), [&](unsigned c) {
         const size_t i1 = std::min(lit, (static_cast<size_t>(c) + 1) * kRun);
         for (size_t i = static_cast<size_t>(c) * kRun; i < i1; ++i)
         {
            double Sv = 0, h = 0;
            PopulationAt(mc, p.lam, sp.a[i], sp.b[i], nb ? &sp.bounds[i * nb] : nullptr, S.t0Sec, Sv, h);
            sv[i] = Sv;
            sh[i] = Sv * h;
         }
      });
      for (size_t i = 0; i < lit; ++i)
      {
         sumS += sv[i];
         sumSH += sh[i];
      }
   }
   p.surveyed = true;
   p.nZLit = sp.n ? static_cast<long>(std::llround(static_cast<double>(p.nZ) * static_cast<double>(lit) /
                                                   static_cast<double>(sp.n)))
                  : 0;
   p.meanSurvival = lit ? sumS / static_cast<double>(lit) : 0.0;
   p.surveyRate = sumS > 0 ? sumSH / sumS : 0.0;
   TimingLog("fl.survey", TimingSince(tSurvey));
}

// The mean-field image of the population's structure (JS meanFieldImage):
// every fluorescent dye with weight 1 on the world-anchored grid, convolved
// with the group's PSF, binned: photons per (photon per dye). Uniform
// illumination over the FOV and its 2 um margin (as the per-dye path's
// query rect). In GPU mode the images are left to SetImages /
// ComputeCpuImages.
bool FluorescenceMovie::Impl::BuildMeanField(Population& p, std::string& err)
{
   // One node per pattern state the movie's frames take (one without a varying pattern): each its own scene under
   // that state's plane factor, so a state's plane spectra and bleach basis stay cached while the pattern steps.
   p.mfBuilt = true;
   const std::vector<long> states = p.meanLight ? std::vector<long>{ -1 } : PatternStates();
   p.mf.assign(states.size(), MeanFieldNode());
   for (size_t j = 0; j < states.size(); ++j)
   {
      p.mf[j].patternState = states[j];
      if (!BuildMeanFieldNode(p, j, err))
         return false;
   }
   // The population's slots no state of the pattern now takes (2026-10-31): a pattern's states after it was switched
   // off, or beyond a pattern with fewer states (a phase drift's may take any slot: kept). Freed after the build, so
   // the new scenes could share their kernel spectra and dye tiles first.
   if (!driftsPhase)
   {
      const int base = (p.structure * 4 + p.state) * kPatternSlots;
      const long keep = varies && !p.meanLight ? period : 1;
      for (int k = static_cast<int>(std::min<long>(keep, kPatternSlots)); k < kPatternSlots; ++k)
      {
         auto it = cache.meanField.find(base + k);
         if (it != cache.meanField.end())
            cache.meanField.erase(it);
      }
   }
   return true;
}

// The test specimen's chrome: per component a scene of the equivalent dyes (persistent, unit dose and collection: camera
// photons per photon per dye) through the PSF at the component's wavelength, under the excitation's shape (a stepping
// pattern: each state's light, one scene per state; else the cycle mean), times the component's photons per equivalent
// dye per frame.
bool FluorescenceMovie::Impl::BuildTestTarget(std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   const double um = S.p.pixelSizeNm / 1000.0;
   const auto t0 = TimingClock::now();
   std::unique_ptr<TtMovie> T(new TtMovie());
   T->states = varies ? PatternStates() : std::vector<long>{ -1 };
   std::set<int> used;
   for (size_t ci = 0; ci < S.ttComps.size(); ++ci)
   {
   const SlideComponent& c = S.ttComps[ci];
   TtMovie::Comp C;
   C.c = c;
   for (const long stateIdx : T->states)
   {
      const int slotKey = kTtSlot0 - (static_cast<int>(ci) * kPatternSlots + (stateIdx < 0 ? 0 : static_cast<int>(stateIdx % kPatternSlots)));
      used.insert(slotKey);
      std::unique_ptr<MeanFieldSlot>& slotPtr = cache.meanField[slotKey];
      if (!slotPtr)
         slotPtr.reset(new MeanFieldSlot());
      MeanFieldSlot& slot = *slotPtr;
      PlaneConvolutionSpec ws;
      ws.originXUm = S.q.originXUm;
      ws.originYUm = S.q.originYUm;
      ws.width = S.W;
      ws.height = S.H;
      ws.pixelUm = um;
      ws.focusWorldUm = S.q.zCullCentreUm;
      ws.slabCentreUm = S.q.zCullCentreUm;
      ws.slabHalfUm = S.q.zHalfRangeUm;
      ws.grid.upscale = static_cast<int>(std::min(4.0, std::max(1.0, O("wf-upscale"))));
      ws.grid.zPlaneNm = std::min(500.0, std::max(5.0, O("wf-plane-nm")));
      ws.marginUm = 2.0;
      ws.kernelCapUm = std::max(0.1, O("wf-kernel-um"));
      ws.eta = 1.0;
      ws.exposureSec = S.expSec;
      ws.unitDose = 1.0;
      ws.bleachingMask = 0;
      ws.persistentMask = ISC_DENSITY_TT_CHROME;
      ws.worldVersion = static_cast<long>(cache.dyeVersion);
      PsfKernelCache K;
      std::string kErr;
      const bool haveK = ScopePsfKernel(spec, KernelWavelengthNm(c.lambdaNm), K, kErr) && K.valid;
      if (haveK)
         ws.grid.upscale = KernelPlanePsf::ValidUpscale(K.oversampling, ws.grid.upscale);
      const double gauss[4] = { um / ws.grid.upscale, c.lambdaNm, O("na"), O("immersion-index") };
      const bool samePsf = slot.psf && slot.psfCache.valid == haveK &&
                           (haveK ? (slot.psfCache.Serial() == K.Serial() && slot.upscale == ws.grid.upscale)
                                  : std::equal(gauss, gauss + 4, slot.gauss));
      if (!samePsf)
      {
         slot.psfCache = haveK ? K : PsfKernelCache();
         slot.upscale = ws.grid.upscale;
         std::copy(gauss, gauss + 4, slot.gauss);
         if (haveK)
            slot.psf.reset(new KernelPlanePsf(slot.psfCache, ws.grid.upscale));
         else
            slot.psf.reset(new GaussianPlanePsf(gauss[0], gauss[1], gauss[2], gauss[3]));
         ++slot.psfVersion;
      }
      ws.psfVersion = slot.psfVersion;
      if (!slot.has)
      {
         slot.scene = PlaneConvolution();
         slot.scene.SetGpuMode(false);
         slot.has = true;
      }
      slot.scene.SetAccelerator(nullptr);
      slot.scene.SetDeferImages(false);
      slot.scene.SetStreamSpectra(stateIdx >= 0);   // (a state's spectra let go after the build, as the labels' states)
      if (shaped)
      {
         auto pf = std::make_shared<ExcitePlaneFactor>();
         pf->ex = stateIdx < 0 ? S.excite : ExciteFor(stateIdx);
         pf->cycleMean = stateIdx < 0;
         pf->shares = c.lineShares;
         pf->pitchUm = um / ws.grid.upscale;
         if (S.window)
            pf->offY += ((S.H - 1) / 2.0 - (S.sensorH - 1) / 2.0 + S.rowY0) * um;
         pf->key.assign(exciteKey.begin(), exciteKey.end() - 1);
         if (!S.excite.Tilted())
            pf->key[kExciteKeyPivot] = 0.0;
         pf->key.push_back(pf->offX);
         pf->key.push_back(pf->offY);
         pf->key.push_back(static_cast<double>(stateIdx));
         pf->key.push_back(pf->pitchUm);
         for (const ExcitationLine& l : c.lineShares)
         {
            pf->key.push_back(l.nm);
            pf->key.push_back(l.share);
         }
         slot.scene.SetPlaneFactor(pf);
      }
      else
         slot.scene.SetPlaneFactor(nullptr);
      const FlatIllumination ill(S.W * um + 2 * ws.marginUm, S.H * um + 2 * ws.marginUm);
      if (!slot.scene.Update(cache.source, ill, ws, *slot.psf, err))
         return false;
      std::vector<float> img(static_cast<size_t>(S.W) * S.H, 0.0f);
      slot.scene.Images().Render({}, img);
      const float k = static_cast<float>(c.perPxUmSec * S.expSec);
      for (float& v : img)
         v *= k;
      T->dyes = std::max(T->dyes, slot.scene.Dyes());
      C.imgs.push_back(std::move(img));
   }
   T->comps.push_back(std::move(C));
   }
   // The slots no component or state of this movie takes (another light path's, a pattern since switched).
   for (auto it = cache.meanField.begin(); it != cache.meanField.end();)
   {
      if (it->first <= kTtSlot0 && it->first > kTtSlot0 - 8 * kPatternSlots && !used.count(it->first))
         it = cache.meanField.erase(it);
      else
         ++it;
   }
   tt = std::move(T);
   TimingLog("fl.tt-setup", TimingSince(t0));
   return true;
}

bool FluorescenceMovie::Impl::BuildMeanFieldNode(Population& p, size_t ni, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   const Group& g = groups[p.group];
   const double um = S.p.pixelSizeNm / 1000.0;
   MeanFieldNode& nd = p.mf[ni];
   const long stateIdx = nd.patternState;
   std::unique_ptr<MeanFieldSlot>& slotPtr =
      cache.meanField[(p.structure * 4 + p.state) * kPatternSlots + (stateIdx < 0 ? 0 : static_cast<int>(stateIdx % kPatternSlots))];
   if (!slotPtr)
      slotPtr.reset(new MeanFieldSlot());
   MeanFieldSlot& slot = *slotPtr;
   PlaneConvolutionSpec ws;
   ws.originXUm = S.q.originXUm;
   ws.originYUm = S.q.originYUm;
   ws.width = S.W;
   ws.height = S.H;
   ws.pixelUm = um;
   ws.focusWorldUm = S.q.zCullCentreUm;
   ws.slabCentreUm = S.q.zCullCentreUm;
   ws.slabHalfUm = S.q.zHalfRangeUm;
   ws.grid.upscale = static_cast<int>(std::min(4.0, std::max(1.0, O("wf-upscale"))));
   ws.grid.zPlaneNm = std::min(500.0, std::max(5.0, O("wf-plane-nm")));
   // TIRF: the light falls by e over its decay depth d (~100-200 nm), so a plane may not be thicker than d / 6 (a dye's
   // plane stands for its height; 2026-11-11, TIRF at d = 154 nm against 10 nm planes: 25 nm 0.47 % rms, 50 nm 1.3 %,
   // 100 nm 3.7 % (20 % on bright pixels); epi and HILO at 100 nm 0.4 %).
   {
      double dMin = 0.0;
      for (int j = 0; j < S.excite.ComponentCount(); ++j)
      {
         const Excitation::Component& c = S.excite.ComponentAt(j);
         if (!c.tirf || c.clipped)
            continue;
         for (const ExcitationLine& l : g.shares)
         {
            const double d = S.excite.ComponentDecayUm(j, l.nm);
            if (d > 0.0 && (dMin == 0.0 || d < dMin))
               dMin = d;
         }
      }
      // The BFP light maps: their shortest evanescent decay (any evanescent part, also beside propagating light).
      if (S.excite.Mapped() && S.excite.Maps() && S.excite.Maps()->Evanescent())
         for (const ExcitationLine& l : g.shares)
         {
            const double d = S.excite.Maps()->DecayPerNm() * l.nm;
            if (d > 0.0 && (dMin == 0.0 || d < dMin))
               dMin = d;
         }
      if (dMin > 0.0)
         ws.grid.zPlaneNm = std::max(5.0, std::min(ws.grid.zPlaneNm, 1000.0 * dMin / kTirfPlanesPerDecay));
   }
   // Drift: the frames are the image shifted, so the lit square and the grid
   // grow by the xy drift (the dyes it brings within the kernel's reach).
   ws.marginUm = 2.0 + DriftMarginUm(S);
   ws.kernelCapUm = std::max(0.1, O("wf-kernel-um"));
   ws.eta = 1.0;
   ws.exposureSec = S.expSec;
   ws.unitDose = 1.0;
   // With a map the dyes go to the scene's weighted (bleaching) channel, one
   // weight per entry (MapEntries); else unit weights. A blink population on a
   // clock the same everywhere (GlobalClock) renders unweighted: the image x
   // its photons per dye in the frame (FramePhotons; it follows a drift).
   p.weighted = mapped && !(p.state == ISC_STATE_BLINK && GlobalClock(p.structure));
   ws.bleachingMask = p.weighted ? 1 << p.structure : 0;
   ws.persistentMask = p.weighted ? 0 : 1 << p.structure;
   ws.worldVersion = static_cast<long>(cache.dyeVersion);
   if (g.kernel.valid)
      ws.grid.upscale = KernelPlanePsf::ValidUpscale(g.kernel.oversampling, ws.grid.upscale);
   // The PlanePsf (and with it the scene's kernel spectra) is kept across
   // movies while the kernel stack (its serial) and the grid pitch, or the
   // Gaussian's parameters, are unchanged.
   const double gauss[4] = { um / ws.grid.upscale, g.lambdaNm, O("na"), O("immersion-index") };
   const bool samePsf = slot.psf && slot.psfCache.valid == g.kernel.valid &&
                        (g.kernel.valid ? (slot.psfCache.Serial() == g.kernel.Serial() && slot.upscale == ws.grid.upscale)
                                        : std::equal(gauss, gauss + 4, slot.gauss));
   if (!samePsf)
   {
      slot.psfCache = g.kernel;
      slot.upscale = ws.grid.upscale;
      std::copy(gauss, gauss + 4, slot.gauss);
      if (g.kernel.valid)
         slot.psf.reset(new KernelPlanePsf(slot.psfCache, ws.grid.upscale));
      else
         slot.psf.reset(new GaussianPlanePsf(gauss[0], gauss[1], gauss[2], gauss[3]));
      ++slot.psfVersion;
   }
   ws.psfVersion = slot.psfVersion;
   // Drift (and the anchor) keep the spectra (focus work on the CPU: the accelerator returns images only).
   const bool shifts = S.driftOn || anchor;
   // The scene's FFT sizes depend on the mode (GPU: powers of two): a mode
   // change starts from a fresh scene. An accelerator the scene does not use (shifts) is the CPU's (2026-10-29: a
   // drifting live WideField frame rebuilt its bleach basis on power-of-two grids, ~1.5x the CPU's work; now the
   // frames are those of the GPU off).
   if (slot.has && slot.scene.AccelTooBig())
      slot.accelTooBig = true;
   // A structured pattern's scenes stay on the CPU: the GPU hosts keep their plane spectra per scene geometry, not
   // per plane factor (a state's fringes would be another state's; M4 makes the states resident). In GPU mode (the
   // viewer's WebGPU movie) too (2026-10-31): a state's images made at once and its spectra let go, as live does --
   // deferred, every state kept its spectra for the host, and the CPU's images of 13-15 states passed the 2 GB heap.
   const bool patterned = S.excite.Patterned();
   const bool cpuScene = shifts || slot.accelTooBig || patterned;   // (an accelerator the scene does not use)
   const bool sceneGpu = (gpuMode && !patterned) || (accel != nullptr && !cpuScene);
   if (!slot.has || slot.gpuMode != sceneGpu)
   {
      slot.scene = PlaneConvolution();
      slot.scene.SetGpuMode(sceneGpu);
      slot.gpuMode = sceneGpu;
      slot.has = true;
      slot.anchored = false;
   }
   // A stepping pattern (one scene per state, a live frame building one state's per movie): the states' scenes share
   // one set of dye tiles (world-anchored; the plane factor applies at the dye-plane spectra; thread-safe) and one
   // store of kernel spectra (the same PSF and grid), from any built slot of this population; and a state's scene
   // keeps its images, not its plane spectra (below). 13 full scenes at a 40 nm pixel passed the viewer's heap
   // (2026-10-31); a focus change re-makes a state's spectra.
   if (varies)
   {
      const int base = (p.structure * 4 + p.state) * kPatternSlots;
      for (int k = 0; k < kPatternSlots; ++k)
      {
         const std::unique_ptr<MeanFieldSlot>& o = cache.meanField[base + k];
         if (o && o.get() != &slot && o->has && o->gpuMode == slot.gpuMode)
         {
            if (o->scene.Tiles() != slot.scene.Tiles())
               slot.scene.SetTiles(o->scene.Tiles());
            slot.scene.ShareKernels(o->scene);
            break;
         }
      }
   }
   // AnchorMeanField: the scene at its anchor while the FOV is within kMeanFieldAnchorUm of it (else a new anchor
   // here), the images shifted by anchor - origin (the FOV over a sample moved by d: the image moves by d).
   nd.shifted = false;
   if (anchor)
   {
      const double ox = S.q.originXUm, oy = S.q.originYUm;
      if (!(slot.anchored && std::fabs(ox - slot.anchorX) <= kMeanFieldAnchorUm &&
            std::fabs(oy - slot.anchorY) <= kMeanFieldAnchorUm))
      {
         slot.anchored = true;
         slot.anchorX = ox;
         slot.anchorY = oy;
      }
      ws.originXUm = slot.anchorX;
      ws.originYUm = slot.anchorY;
      const double pitchUm = um / ws.grid.upscale;
      nd.shiftX = (slot.anchorX - ox) / pitchUm;
      nd.shiftY = (slot.anchorY - oy) / pitchUm;
      nd.shifted = nd.shiftX != 0.0 || nd.shiftY != 0.0;
   }
   slot.scene.SetKeepSpectra(shifts);
   slot.scene.SetStreamSpectra(varies && !p.meanLight);   // (a state's spectra let go after the build: made a batch at a time)
   slot.scene.SetAccelerator(cpuScene ? nullptr : accel);
   // Live (the MM adapter's, SetLiveAsyncBasis): the next bleach basis made ahead on a thread of its own.
   slot.scene.SetAsyncBasis(cache.live && g_liveAsyncBasis.load());
   // GPU mode: the images wait for the GPU host (SetMeanFieldImages), a weighted scene's those of its basis (below; not
   // a blink population's: its weights change every frame).
   nd.deferred = gpuMode && sceneGpu && !shifts && !(p.weighted && p.state == ISC_STATE_BLINK);
   slot.scene.SetDeferImages(nd.deferred);
   // A shaped excitation: each dye plane's factor per cell.
   if (shaped)
   {
      auto pf = std::make_shared<ExcitePlaneFactor>();
      pf->ex = stateIdx < 0 ? S.excite : ExciteFor(stateIdx);
      pf->cycleMean = stateIdx < 0;
      pf->shares = g.shares;
      pf->pitchUm = um / ws.grid.upscale;
      if (anchor)
      {
         // The beam stays with the FOV: its axis is the scene's + (anchor - origin), in 0.25 um steps (a step re-weights
         // the scene; exact, every frame would refocus it every frame).
         pf->offX = std::round((slot.anchorX - S.q.originXUm) / 0.25) * 0.25;
         pf->offY = std::round((slot.anchorY - S.q.originYUm) / 0.25) * 0.25;
      }
      // A window of the sensor (a movie in strips): the beam's axis is the sensor's, the scene's is the window's centre.
      if (S.window)
         pf->offY += ((S.H - 1) / 2.0 - (S.sensorH - 1) / 2.0 + S.rowY0) * um;
      // Not the focus (exciteKey's last entry: the factor reads world heights), nor the pivot (it follows the focus)
      // unless the beam is tilted: with them every focus step re-made the scene's weights and its bleach basis, 170 ms
      // per z step of a live WideField scrub (2026-10-14). A HILO sheet does move with the focus.
      pf->key.assign(exciteKey.begin(), exciteKey.end() - 1);
      if (!S.excite.Tilted())
         pf->key[kExciteKeyPivot] = 0.0;
      pf->key.push_back(pf->offX);
      pf->key.push_back(pf->offY);
      pf->key.push_back(static_cast<double>(stateIdx));
      pf->key.push_back(pf->pitchUm);
      for (const ExcitationLine& l : g.shares)
      {
         pf->key.push_back(l.nm);
         pf->key.push_back(l.share);
      }
      slot.scene.SetPlaneFactor(pf);
   }
   else
      slot.scene.SetPlaneFactor(nullptr);
   const FlatIllumination ill(S.W * um + 2 * ws.marginUm, S.H * um + 2 * ws.marginUm);
   const auto tPhase = TimingClock::now();
   if (!slot.scene.Update(cache.source, ill, ws, *slot.psf, err))
      return false;
   TimingLog("fl.mean-field-scene", TimingSince(tPhase));
   // A varying pattern: between a state's movies the dyes were lit by the other states (a live producer's frames step
   // through them), so the state's bleach basis no longer holds them: a movie at another first frame makes a new one
   // (one image; the first frame left the plane factor's key on 2026-10-31, and with it this reset).
   // Live (one frame per movie, no drift, not fresh-basis): the state keeps its basis across the cycles and makes the
   // next one an image per frame (PlaneConvolution::RenderFrameProgressive, 2026-11-11: SIM2D WideField 256 px live
   // ~270 -> ~130 ms a frame natively, one thread; frames within the basis' tolerance of the exact ones).
   // 2026-11-13: also a plain live scene (no pattern; not the adapter's, whose async basis makes the next one on a
   // thread): its successor made a few planes per frame (PlaneConvolution::SetSuccessorOnly), not ~100-170 ms at once.
   const bool plainLive = !varies && cache.live && !g_liveAsyncBasis.load();
   nd.progressive = (varies || plainLive) && !p.meanLight && S.N == 1 && !shifts && !S.freshBasis;
   slot.scene.SetSuccessorOnly(nd.progressive && !varies);
   if (varies && !p.meanLight && !nd.progressive && (!slot.frame0Set || slot.frame0 != S.frame0))
      slot.scene.ForgetBleachBasis();
   slot.frame0 = S.frame0;
   slot.frame0Set = true;
   nd.slot = &slot;
   nd.ws = ws;
   if (p.weighted)
   {
      // A map: each weight entry's clock (MapEntries: per world tile and height band), frame 0's mean photons per dye
      // at it (wb0), a rate population's decay per entry (rates: frame f is wb0 exp(-rate f exposure),
      // RateWeightedFrame; the same everywhere: one decay).
      auto tW = TimingClock::now();
      const DensityGridSpec& gr = slot.scene.Grid();
      const double spanSec = nd.progressive && varies ? kLiveStateSpanSec : std::max(kBasisSpanSec, S.N * S.expSec);
      p.ent = MapEntriesFor(*map, p, gr, slot, S.t0Sec, spanSec, S.expSec, &cache);
      const MapEntries& E = *p.ent;
      const MapClock& mc = map->s[static_cast<size_t>(p.structure)];
      // Each entry's photons per dye in the frame at tSec (PopulationPhotons, an entry like the one before it: its
      // value).
      auto weightsAt = [&](const MapEntries& En, double tSec, std::vector<float>& wb) {
         const size_t n = En.Count();
         wb.assign(n, 0.0f);
         // (In runs on all cores, 2026-11-29: an entry's value is its clock pair's alone, so a run's first entry is
         // made afresh and the values are the serial loop's.)
         constexpr size_t kRun = 1 << 13;
         ParallelFor(static_cast<unsigned>((n + kRun - 1) / kRun), [&](unsigned c) {
            double la = std::numeric_limits<double>::quiet_NaN(), lb = la;
            float lv = 0.0f;
            const size_t i0 = static_cast<size_t>(c) * kRun, i1 = std::min(n, i0 + kRun);
            for (size_t i = i0; i < i1; ++i)
            {
               const double* bd = En.Bounds(i);
               if (!(i > i0 && En.a[i] == la && En.b[i] == lb && (!bd || std::equal(bd, bd + En.nBounds, En.Bounds(i - 1)))))
               {
                  lv = static_cast<float>(PopulationPhotons(mc, p.lam, p.rate, En.a[i], En.b[i], bd, tSec, S.expSec));
                  la = En.a[i];
                  lb = En.b[i];
               }
               wb[i] = lv;
            }
         });
      };
      // A live state's window changed to the one its next basis was made for: that basis (no pause).
      if (nd.progressive && varies && p.state != ISC_STATE_BLINK)
         slot.scene.AdoptPrepared(E.edges, slot.cellMap, E.rates, spanSec, E.tqSec);
      // A live stepping pattern's state holds its basis to kLiveStateBasisTol (fewer images per window); any other
      // scene to the default.
      slot.scene.SetBasisTolerance(nd.progressive && varies ? kLiveStateBasisTol : PlaneConvolution::kBasisTolerance);
      slot.scene.SetWeightBands(E.edges);
      slot.scene.SetWeightMap(slot.cellMap);
      nd.sceneZ = zStage;
      if (p.state == ISC_STATE_BLINK)
      {
         slot.scene.UsedWeights(p.used);
         BlinkWeights(p, 0, p.wb0);
         slot.scene.SetWeightRates(nullptr, 0.0);
      }
      else
      {
         weightsAt(E, S.t0Sec, p.wb0);
         p.rates = E.rates;
         p.decay = E.decay0;
         // The basis holds kBasisSpanSec, or the movie: its Chebyshev terms in the rates.
         slot.scene.SetWeightRates(p.rates, spanSec);
         // A live state under a map that changes with height: from half its window on, the next window's entries and
         // their weights at its start, for the scene's next basis (made a part per frame, taken at the change).
         slot.scene.SetWindowed(nd.progressive && varies && E.zDep);
         if (nd.progressive && varies && E.zDep && S.t0Sec >= E.tqSec + 0.5 * spanSec)
         {
            const double tNext = E.tqSec + spanSec;
            auto En = MapEntriesFor(*map, p, gr, slot, tNext, spanSec, S.expSec, &cache, false);
            if (En->zDep && En->tqSec == tNext && !slot.scene.Prepared(En->edges, slot.cellMap, En->rates, tNext))
            {
               std::vector<float> wbNext;
               weightsAt(*En, tNext, wbNext);
               slot.scene.PrepareNext(En->edges, slot.cellMap, En->rates, spanSec, wbNext, tNext);
            }
         }
         // Several frames (or the GPU's images): the whole basis at once, anchored at frame 0 -- a frame it holds
         // renders from its images, one it does not anchors a new one --, unless the scene's holds frame 0 already (a
         // host's next movie at the same pose).
         nd.anchored = false;
         // A stepping pattern's state in few of the movie's frames: those frames alone (kStateBasisImages).
         nd.perFrame = false;
         if (varies && !p.meanLight && !shifts && !nd.deferred && S.N > 1)
         {
            long uses = 0;
            for (long f = 0; f < S.N; ++f)
               uses += StateOf(f) == nd.patternState ? 1 : 0;
            nd.perFrame = uses < kStateBasisImages;
         }
         if ((S.N > 1 || nd.deferred) && !nd.perFrame && S.freshBasis)
         {
            // fresh-basis: this movie's own basis, anchored at its frame 0 (an earlier movie's, anchored elsewhere,
            // gives the same frames within a few ADU, not bit for bit).
            slot.scene.TakeAsyncBasis(false);
            slot.scene.SetBleachWeights(p.wb0, false);
            nd.anchored = slot.scene.AnchorDecay(p.wb0, nd.anchor);
         }
         else if ((S.N > 1 || nd.deferred) && !nd.perFrame)
         {
            slot.scene.TakeAsyncBasis(false);   // (one made: taken)
            nd.anchored = slot.scene.AnchorDecay(p.wb0, nd.anchor);
            std::vector<double> a;
            // (One being made: waited for, not made again.)
            if (!nd.anchored && !slot.scene.BleachCoefficients(p.wb0, a) && slot.scene.TakeAsyncBasis(true))
               nd.anchored = slot.scene.AnchorDecay(p.wb0, nd.anchor);
            if (!nd.anchored && !slot.scene.BleachCoefficients(p.wb0, a))
            {
               slot.scene.SetBleachWeights(p.wb0, false);
               nd.anchored = slot.scene.AnchorDecay(p.wb0, nd.anchor);
            }
         }
      }
      TimingLog("fl.mean-field-weights", TimingSince(tW));
      if (!nd.deferred)
      {
         tW = TimingClock::now();
         WeightedImage(p, ni, nd.image);
         TimingLog("fl.mean-field-render", TimingSince(tW));
      }
   }
   else if (!gpuMode || !sceneGpu || anchor)
      TakeImage(p, ni);
   if (varies && !nd.deferred)
      slot.scene.ReleaseSpectra();   // (a stepping pattern: the images stay, the spectra go; above)
   return true;
}

void FluorescenceMovie::Impl::WeightedImage(Population& p, size_t j, std::vector<float>& img)
{
   img.assign(static_cast<size_t>(S.W) * S.H, 0.0f);
   const MeanFieldNode& nd = p.mf[j];
   if (nd.shifted)
      nd.slot->scene.RenderFrameShifted(p.wb0, nd.shiftX, nd.shiftY, img);
   else if (nd.perFrame)
   {
      // (Only frame 0 reads this image, RateWeightedFrame: another state's node leaves it dark.)
      if (nd.patternState == StateOf(0))
         nd.slot->scene.RenderExact(p.wb0, img);
   }
   else if (nd.progressive)
      nd.slot->scene.RenderFrameProgressive(p.wb0, img);
   else
      nd.slot->scene.RenderFrame(p.wb0, img);
}

double FluorescenceMovie::Impl::FramePhotons(const Population& p, long f) const
{
   if (p.state == ISC_STATE_BLINK)
      return BlinkPhotons(p.mode, p.rate, p.blinkSegs, p.blinkClock + p.blinkRate * (f * S.expSec), p.blinkRate,
                          S.expSec);
   const double tf0 = S.t0Sec + f * S.expSec;
   return MeanPhotons(p.rate, p.lambda, tf0, tf0 + S.expSec);
}

const std::vector<float>& FluorescenceMovie::Impl::ImageAt(Population& p, size_t j, double z)
{
   MeanFieldNode& nd = p.mf[j];
   if (z == zStage || !nd.slot)
      return nd.image;
   auto it = nd.imageAt.find(z);
   if (it != nd.imageAt.end())
      return it->second;
   PlaneConvolutionSpec ws = nd.ws;
   ws.focusWorldUm = ws.slabCentreUm = S.q.zRefUm + z;
   const double um = S.p.pixelSizeNm / 1000.0;
   const FlatIllumination ill(S.W * um + 2 * ws.marginUm, S.H * um + 2 * ws.marginUm);
   std::vector<float>& img = nd.imageAt[z];
   img.assign(static_cast<size_t>(S.W) * S.H, 0.0f);
   std::string err;
   nd.slot->scene.SetDeferImages(false);
   if (nd.slot->scene.Update(cache.source, ill, ws, *nd.slot->psf, err))
   {
      if (p.weighted)
         WeightedImage(p, j, img);
      else if (nd.shifted && nd.slot->scene.Images().HasSpectra())
         RenderShiftedImages(nd.slot->scene.Images(), nullptr, 0.0, {}, nd.shiftX, nd.shiftY, img);
      else
         nd.slot->scene.Images().Render({}, img);
   }
   return img;
}

void FluorescenceMovie::Impl::DriftMeanField(Population& p, size_t j, long f, double z, const DriftNm& d,
                                             std::vector<float>& img)
{
   MeanFieldNode& nd = p.mf[j];
   if (!nd.slot)
      return;
   PlaneConvolution& scene = nd.slot->scene;
   // A weighted population's weights in frame f: frame 0's, with rates each entry f exposures on (without, the caller
   // scales the image by the common decay); the foci's images hold the basis anchored at driftAnchor: a frame it does
   // not hold anchors a new one (and new images).
   std::vector<float> wb;
   std::vector<double> coef;
   bool haveCoef = false;   // coef is wb's on the scene's basis as it stands (no image made since)
   auto tD = TimingClock::now();
   if (p.weighted)
   {
      wb = p.wb0;
      if (p.rates && p.rates->size() == wb.size() && f > 0)
      {
         const std::vector<float>& rate = *p.rates;
         const double k = f * S.expSec;
         // (each entry its own: on all cores, ~1 M entries per population and frame)
         constexpr size_t kRun = 1 << 14;
         ParallelFor(static_cast<unsigned>((wb.size() + kRun - 1) / kRun), [&](unsigned c) {
            const size_t e = std::min(wb.size(), (static_cast<size_t>(c) + 1) * kRun);
            for (size_t i = static_cast<size_t>(c) * kRun; i < e; ++i)
               if (wb[i] != 0.0f)
                  wb[i] = static_cast<float>(p.wb0[i] * std::exp(-k * rate[i]));
         });
      }
      haveCoef = nd.driftAnchored && scene.BleachCoefficients(wb, coef);
      if (!haveCoef)
      {
         nd.driftAnchor = wb;
         nd.driftAnchored = true;
         nd.driftImages.clear();
         nd.driftBasisSerial = 0;
      }
   }
   driftSecWeights += TimingSince(tD);
   tD = TimingClock::now();
   int k = 0;
   double w = 0.0;
   driftGrid.Weights(d.z, k, w);
   const double um = S.p.pixelSizeNm / 1000.0;
   auto imagesAt = [&](int kk) -> const PlaneImages* {
      // The sample dz higher: the focal plane dz lower in it.
      const double focus = S.q.zRefUm + z - driftGrid.DzNm(kk) / 1000.0;
      auto it = nd.driftImages.find(focus);
      if (it != nd.driftImages.end())
         return &it->second;
      PlaneConvolutionSpec ws = nd.ws;
      ws.focusWorldUm = ws.slabCentreUm = focus;
      const FlatIllumination ill(S.W * um + 2 * ws.marginUm, S.H * um + 2 * ws.marginUm);
      std::string err;
      scene.SetDeferImages(false);
      if (!scene.Update(cache.source, ill, ws, *nd.slot->psf, err))
         return nullptr;
      haveCoef = false;
      if (p.weighted)
      {
         // Every focus's basis alike, the anchor's: made once, its images taken again at each new focus.
         if (!(nd.driftBasisSerial && scene.RefocusBleachImages(nd.driftBasisSerial)))
         {
            scene.SetBleachWeights(nd.driftAnchor, !p.rates);
            nd.driftBasisSerial = scene.BasisSerial();
         }
      }
      else if (!scene.Images().HasSpectra())
         scene.ComputeCpuImages();
      return &(nd.driftImages[focus] = scene.Images());
   };
   const PlaneImages* i0 = imagesAt(k);
   const PlaneImages* i1 = (w != 0.0 && k + 1 < driftGrid.n) ? imagesAt(k + 1) : nullptr;
   if (!i0)
      return;
   driftSecImages += TimingSince(tD);
   tD = TimingClock::now();
   if (p.weighted && !haveCoef && !scene.BleachCoefficients(wb, coef))
      coef = scene.AnchorCoefficients();
   driftSecCoef += TimingSince(tD);
   tD = TimingClock::now();
   const double pitchNm = scene.Grid().pitchUm * 1000.0;
   RenderShiftedImages(*i0, i1, i1 ? w : 0.0, coef, d.x / pitchNm, d.y / pitchNm, img);
   driftSecShift += TimingSince(tD);
}

void FluorescenceMovie::Impl::TakeImage(Population& p, size_t j)
{
   MeanFieldNode& nd = p.mf[j];
   nd.slot->scene.SetDeferImages(false);   // (its images are in: what follows is the CPU's)
   if (p.weighted)
   {
      WeightedImage(p, j, nd.image);
      return;
   }
   nd.image.assign(static_cast<size_t>(S.W) * S.H, 0.0f);
   if (nd.shifted && !nd.slot->scene.Images().HasSpectra())
      nd.slot->scene.ComputeCpuImages();   // (images made without spectra: again, with them)
   if (nd.shifted && nd.slot->scene.Images().HasSpectra())
      RenderShiftedImages(nd.slot->scene.Images(), nullptr, 0.0, {}, nd.shiftX, nd.shiftY, nd.image);
   else
      nd.slot->scene.Images().Render({}, nd.image);
}

// A dye's identity in a running image (its position and aux draw; the query
// origin is part of the image's key).
uint64_t RunningDyeId(const BlinkEvent& e)
{
   uint64_t h = 1469598103934665603ull;
   for (double v : { e.xUm, e.yUm, e.zNm, e.aux })
   {
      uint64_t b;
      std::memcpy(&b, &v, sizeof b);
      h = (h ^ b) * 1099511628211ull;
      h ^= h >> 29;
   }
   return h;
}

// The unit splats of dyes (sign each) into img: with a kernel and many dyes on
// row bands on all cores, each band adding every dye in order, so every pixel
// sums the same terms in the same order as one thread (bit-identical).
void SplatUnits(std::vector<double>& img, unsigned W, unsigned H, const std::vector<const BlinkEvent*>& dyes,
                const std::vector<double>& signs, const Group& g, double zStage, double pixelNm, double dxPx,
                double dyPx)
{
   const size_t n = dyes.size();
   if (!g.kernel.valid || n < 16)
   {
      for (size_t i = 0; i < n; ++i)
         SplatUnit(img, W, H, *dyes[i], g, zStage, pixelNm, signs[i], dxPx, dyPx);
      return;
   }
   std::vector<SplatPlan> plans(n);
   std::vector<char> ok(n, 0);
   ParallelFor(static_cast<unsigned>(n), [&](unsigned i) {
      const BlinkEvent& e = *dyes[i];
      const double xPx = e.xUm * 1000.0 / pixelNm + dxPx, yPx = e.yUm * 1000.0 / pixelNm + dyPx;
      ok[i] = PlanSplat(g.kernel, g.kernel.NearestZIndex(e.zNm / 1000.0 - zStage), xPx, yPx, 1.0,
                        g.kernel.interpMode, plans[i]);
   });
   const unsigned bands = std::max(1u, std::min(H, 64u));
   ParallelFor(bands, [&](unsigned b) {
      const int y0 = static_cast<int>(static_cast<uint64_t>(H) * b / bands);
      const int y1 = static_cast<int>(static_cast<uint64_t>(H) * (b + 1) / bands);
      for (size_t i = 0; i < n; ++i)
         if (ok[i] && dyes[i]->excite * signs[i] != 0.0)
            SplatUnitInto(img, W, H, g.kernel, plans[i], dyes[i]->excite != 1.0 ? signs[i] * dyes[i]->excite : signs[i],
                          y0, y1);
   });
}

void FluorescenceMovie::Impl::AdvanceAcc(Population& p, long f, double z, double dxPx, double dyPx)
{
   const Group& g = groups[p.group];
   const double pixelNm = S.p.pixelSizeNm;
   if (p.accFrame >= 0 && (p.accZ != z || p.accDx != dxPx || p.accDy != dyPx))
      p.accFrame = -1;   // another focal plane or a moved sample: start the running image afresh
   p.accZ = z;
   p.accDx = dxPx;
   p.accDy = dyPx;
   std::vector<const BlinkEvent*> dyes;
   std::vector<double> signs;
   auto covers = [](const BlinkEvent& e, long fr) { return e.tStart <= fr && e.tEnd >= fr + 1; };
   if (p.accFrame < 0)
   {
      // Live: the last movie's running image at this geometry, updated by the
      // dyes that entered or left it.
      std::vector<uint64_t> key;
      MovieCache::RunningImage* run = nullptr;
      if (carry && (!varies || p.meanLight))
      {
         auto bits = [&](double v) {
            uint64_t b;
            std::memcpy(&b, &v, sizeof b);
            key.push_back(b);
         };
         for (double v : { static_cast<double>(S.W), static_cast<double>(S.H), pixelNm, S.q.originXUm,
                           S.q.originYUm, z, dxPx, dyPx, g.sigmaPx, static_cast<double>(g.kernel.valid),
                           static_cast<double>(g.kernel.interpMode) })
            bits(v);
         key.push_back(static_cast<uint64_t>(reinterpret_cast<uintptr_t>(g.kernel.data.get())));
         for (double v : exciteKey)
            bits(v);
         key.push_back(cache.version);
         key.push_back(cache.dyeVersion);
         run = &cache.running[p.structure * 4 + p.state];
      }
      std::vector<std::pair<uint64_t, const BlinkEvent*>> now;
      for (const BlinkEvent& e : p.wins)
         if (covers(e, f))
            now.push_back({ run ? RunningDyeId(e) : 0, &e });
      auto byId = [](const std::pair<uint64_t, const BlinkEvent*>& a, const std::pair<uint64_t, const BlinkEvent*>& b) {
         return a.first < b.first;
      };
      bool built = false;
      if (run && run->key == key && run->carried < 256 && run->acc.size() == static_cast<size_t>(S.W) * S.H)
      {
         std::vector<std::pair<uint64_t, const BlinkEvent*>> sorted = now;
         std::sort(sorted.begin(), sorted.end(), byId);
         size_t i = 0, j = 0;
         while (i < run->in.size() || j < sorted.size())
         {
            if (j == sorted.size() || (i < run->in.size() && run->in[i].first < sorted[j].first))
            {
               dyes.push_back(&run->in[i++].second);
               signs.push_back(-1);
            }
            else if (i == run->in.size() || sorted[j].first < run->in[i].first)
            {
               dyes.push_back(sorted[j++].second);
               signs.push_back(1);
            }
            else
            {
               ++i;
               ++j;
            }
         }
         if (dyes.size() < now.size())   // fewer changes than a fresh build
         {
            p.acc.swap(run->acc);
            SplatUnits(p.acc, S.W, S.H, dyes, signs, g, z, pixelNm, dxPx, dyPx);
            run->carried++;
            built = true;
         }
         dyes.clear();
         signs.clear();
      }
      if (!built)
      {
         // In the windows' order (the reference's summation order).
         p.acc.assign(static_cast<size_t>(S.W) * S.H, 0.0);
         for (const auto& d : now)
         {
            dyes.push_back(d.second);
            signs.push_back(1);
         }
         SplatUnits(p.acc, S.W, S.H, dyes, signs, g, z, pixelNm, dxPx, dyPx);
         if (run)
            run->carried = 0;
      }
      if (run)
      {
         std::sort(now.begin(), now.end(), byId);
         run->key = key;
         run->in.clear();
         run->in.reserve(now.size());
         for (const auto& d : now)
            run->in.push_back({ d.first, *d.second });
         run->acc = p.acc;   // the image at frame f (later frames of this movie update p.acc only)
      }
   }
   else
   {
      for (const BlinkEvent& e : p.wins)
      {
         const bool was = covers(e, p.accFrame), isNow = covers(e, f);
         if (was != isNow)
         {
            dyes.push_back(&e);
            signs.push_back(isNow ? 1 : -1);
         }
      }
      SplatUnits(p.acc, S.W, S.H, dyes, signs, g, z, pixelNm, dxPx, dyPx);
   }
   p.accFrame = f;
}

namespace {
// One grid focus's background map, in two parts (photons per pixel per frame): lat = the flat background x the beam's
// footprint on the coverslip, im = the free imagers' collected columns.
struct BgSlice
{
   std::vector<double> lat, im;
};
// What a slice is made from (the focus is the grid's: pivotUm = k x kBackgroundFocusStepUm).
struct BgJob
{
   std::vector<double> key;   // everything but the focus, and then k
   ExcitationSpec es;
   unsigned W = 0, H = 0;
   unsigned rowY0 = 0, sensorH = 0;   // a window's first row and the sensor's rows (0: no window); ImagerMap's grid
   double um = 0, axisX = 0, axisY = 0, H0 = 0, expSec = 0, backgroundPhotons = 0;
   std::vector<ImagerSource> sources;
   double nodesPerScale = 3;   // Excitation::ImagerMap's grid (the background's; the slide's finer)
};

BgSlice MakeBgSlice(const BgJob& j)
{
   const Excitation ex(j.es);
   const std::vector<double> imMap =
      ex.ImagerMap(j.W, j.H, j.um, j.axisX, j.axisY, j.H0, j.sources, j.nodesPerScale, j.rowY0, j.sensorH);
   BgSlice s;
   const size_t n = static_cast<size_t>(j.W) * j.H;
   s.lat.resize(n);
   s.im.resize(n);
   ParallelFor(j.H, [&](unsigned y) {
      for (unsigned x = 0; x < j.W; x++)
      {
         const double dx = x * j.um - j.axisX, dy = y * j.um - j.axisY;
         const size_t k = static_cast<size_t>(y) * j.W + x;
         double im = imMap[k];
         im *= j.expSec;
         s.im[k] = im;
         // (A beam set: its first frame's pattern on the coverslip; the movie makes the other frames' itself.)
         s.lat[k] = j.backgroundPhotons *
                    (ex.Patterned() ? ex.At(dx, dy, 0.0, ExcitationShares{ { ex.Spec().lambdaRefNm, 1.0 } })
                                    : ex.Lateral(dx, dy, 0.0));
      }
   });
   return s;
}

// The grid's slices, most recently used last, at most kSlices and kBytes; the slices in the making (the prefetch
// worker's or another movie's) are waited for, not made twice.
class BgMapCache
{
public:
   static BgMapCache& Get()
   {
      static BgMapCache c;
      return c;
   }
   ~BgMapCache() { Shutdown(); }
   double Bytes()
   {
      std::lock_guard<std::mutex> lk(m_);
      double b = 0.0;
      for (const auto& e : slices_)
         b += VectorBytes(e.second->lat) + VectorBytes(e.second->im);
      return b;
   }

   std::shared_ptr<const BgSlice> Slice(const BgJob& j)
   {
      std::unique_lock<std::mutex> lk(m_);
      for (;;)
      {
         for (auto it = slices_.begin(); it != slices_.end(); ++it)
            if (it->first == j.key)
            {
               auto s = it->second;
               slices_.splice(slices_.end(), slices_, it);
               return s;
            }
         if (!InFlight(j.key))
            break;
         cv_.wait(lk);
      }
      // Not queued for the worker any more: this thread makes it.
      for (auto it = queue_.begin(); it != queue_.end(); ++it)
         if (it->key == j.key)
         {
            queue_.erase(it);
            break;
         }
      making_.push_back(j.key);
      lk.unlock();
      const auto t = TimingClock::now();
      auto s = std::make_shared<const BgSlice>(MakeBgSlice(j));
      TimingLog("fl.bg-map", TimingSince(t));
      lk.lock();
      Done(j.key, s);
      return s;
   }

   // Queue slices for the worker (the ones not made, queued or in the making); the queue keeps the latest few.
   void Prefetch(std::vector<BgJob> jobs)
   {
      {
         std::lock_guard<std::mutex> lk(m_);
         wanted_ = jobs;   // (MakeWanted: a host without the worker makes them in its spare time)
      }
#ifndef __EMSCRIPTEN__
      std::lock_guard<std::mutex> lk(m_);
      if (!prefetch_ || stop_)
         return;
      for (BgJob& j : jobs)
      {
         bool have = InFlight(j.key);
         for (const auto& e : slices_)
            have = have || e.first == j.key;
         for (const BgJob& q : queue_)
            have = have || q.key == j.key;
         if (!have)
            queue_.push_back(std::move(j));
      }
      while (queue_.size() > kQueue)
         queue_.pop_front();
      if (!worker_.joinable() && !queue_.empty())
         worker_ = std::thread([this] { Work(); });
      cv_.notify_all();
#else
      (void)jobs;
#endif
   }

   // The slices asked for last (the focus grid's neighbours of the last frame's) that are not made yet, made here
   // while budgetMs lasts (one is started when most of the last one's time is left): the viewer's spare time between
   // frames, where no worker thread makes them (2026-11-29: a DNA-PAINT focus scrub made a map at every 0.25 um
   // crossing, in the frame). True when none is missing.
   bool MakeWanted(double budgetMs)
   {
      const auto t0 = TimingClock::now();
      for (;;)
      {
         BgJob j;
         bool found = false;
         {
            std::lock_guard<std::mutex> lk(m_);
            for (const BgJob& w : wanted_)
            {
               bool have = InFlight(w.key);
               for (const auto& e : slices_)
                  have = have || e.first == w.key;
               if (!have)
               {
                  j = w;
                  found = true;
                  break;
               }
            }
         }
         if (!found)
            return true;
         const double left = budgetMs - 1000.0 * TimingSince(t0);
         if (!(left > 0) || left < 0.6 * lastMakeMs_)
         {
            lastMakeMs_ *= 0.7;
            return false;
         }
         const auto t = TimingClock::now();
         Slice(j);
         lastMakeMs_ = 1000.0 * TimingSince(t);
         TimingLog("fl.bg-map-ahead", TimingSince(t));
      }
   }

   void SetPrefetch(bool on)
   {
      {
         std::lock_guard<std::mutex> lk(m_);
         prefetch_ = on;
         if (on)
            stop_ = false;
         else
            queue_.clear();
      }
      cv_.notify_all();
   }

   void Shutdown()
   {
      {
         std::lock_guard<std::mutex> lk(m_);
         stop_ = true;
         prefetch_ = false;
         queue_.clear();
      }
      cv_.notify_all();
#ifndef __EMSCRIPTEN__
      if (worker_.joinable())
         worker_.join();
#endif
   }

private:
   static constexpr size_t kSlices = 12, kQueue = 4;
   static constexpr size_t kBytes = 192u << 20;

   bool InFlight(const std::vector<double>& key) const
   {
      for (const auto& k : making_)
         if (k == key)
            return true;
      return false;
   }
   // (under m_)
   void Done(const std::vector<double>& key, const std::shared_ptr<const BgSlice>& s)
   {
      for (auto it = making_.begin(); it != making_.end(); ++it)
         if (*it == key)
         {
            making_.erase(it);
            break;
         }
      slices_.emplace_back(key, s);
      size_t bytes = 0;
      for (const auto& e : slices_)
         bytes += (e.second->lat.size() + e.second->im.size()) * sizeof(double);
      while (slices_.size() > 1 && (slices_.size() > kSlices || bytes > kBytes))
      {
         bytes -= (slices_.front().second->lat.size() + slices_.front().second->im.size()) * sizeof(double);
         slices_.pop_front();
      }
      cv_.notify_all();
   }
#ifndef __EMSCRIPTEN__
   void Work()
   {
      std::unique_lock<std::mutex> lk(m_);
      for (;;)
      {
         cv_.wait(lk, [&] { return stop_ || !queue_.empty(); });
         if (stop_)
            return;
         BgJob j = std::move(queue_.back());   // the latest request first
         queue_.pop_back();
         making_.push_back(j.key);
         lk.unlock();
         const auto t = TimingClock::now();
         auto s = std::make_shared<const BgSlice>(MakeBgSlice(j));
         TimingLog("fl.bg-map-prefetch", TimingSince(t));
         lk.lock();
         Done(j.key, s);
      }
   }
#endif

   std::mutex m_;
   std::condition_variable cv_;
   std::list<std::pair<std::vector<double>, std::shared_ptr<const BgSlice>>> slices_;
   std::vector<std::vector<double>> making_;
   std::deque<BgJob> queue_;
   std::vector<BgJob> wanted_;
   double lastMakeMs_ = 0;
#ifndef __EMSCRIPTEN__
   std::thread worker_;   // the prefetch (the WASM viewer has no threads)
#endif
   bool prefetch_ = false, stop_ = false;
};

// The background map of job at its focus (job.es.pivotUm): the grid's foci around it (kBackgroundFocusStepUm apart; on a
// grid focus: that one alone), blended linearly, the neighbours prefetched. A focus move reuses the grid's maps (and the
// prefetched neighbours) instead of making a new map (~0.2 s at 256 px). The blend is exact on the grid; in between it is
// the linear interpolation of smooth maps (the defocused imager; HILO's sheet moving tan theta_s um per um of focus).
// The last finished background maps (Begin: the blend of two slices as floats, the imager's part and its mean), by
// the job's key + focus: the two used last.
struct BgDoneMemo
{
   struct Entry
   {
      std::vector<double> key;
      std::vector<float> map, im;
      double mean = 0;
   };
   std::mutex mu;
   std::deque<Entry> done;
   static BgDoneMemo& Get()
   {
      static BgDoneMemo* d = new BgDoneMemo;
      return *d;
   }
   bool Take(const std::vector<double>& key, std::vector<float>& map, std::vector<float>& im, double& mean)
   {
      std::lock_guard<std::mutex> lock(mu);
      for (const Entry& e : done)
         if (e.key == key && e.map.size() == map.size())
         {
            map = e.map;
            if (!e.im.empty())
               im = e.im;
            mean = e.mean;
            return true;
         }
      return false;
   }
   void Put(std::vector<double> key, const std::vector<float>& map, const std::vector<float>& im, double mean)
   {
      std::lock_guard<std::mutex> lock(mu);
      done.push_front({ std::move(key), map, im, mean });
      while (done.size() > 2)
         done.pop_back();
   }
   size_t Bytes()
   {
      std::lock_guard<std::mutex> lock(mu);
      size_t b = 0;
      for (const Entry& e : done)
         b += (e.map.capacity() + e.im.capacity()) * sizeof(float);
      return b;
   }
};

void BlendedBgSlice(const BgJob& job, std::vector<double>& im, std::vector<double>& lat)
{
   const double step = kBackgroundFocusStepUm, pivot = job.es.pivotUm;
   const double k0 = std::floor(pivot / step), t = (pivot - k0 * step) / step;
   auto at = [&](double k) {
      BgJob jk = job;
      jk.es.pivotUm = k * step;
      jk.key.push_back(k);
      return jk;
   };
   const std::shared_ptr<const BgSlice> A = BgMapCache::Get().Slice(at(k0));
   const std::shared_ptr<const BgSlice> B = t > 0.0 ? BgMapCache::Get().Slice(at(k0 + 1)) : nullptr;
   BgMapCache::Get().Prefetch({ at(k0 + 1), at(k0 - 1), at(k0 + 2) });
   const size_t n = A->im.size();
   im.resize(n);
   lat.resize(n);
   for (size_t k = 0; k < n; ++k)
   {
      im[k] = B ? (1.0 - t) * A->im[k] + t * B->im[k] : A->im[k];
      lat[k] = B ? (1.0 - t) * A->lat[k] + t * B->lat[k] : A->lat[k];
   }
}
} // namespace

void SetScopeShortcuts(bool on)
{
   g_scopeShortcuts = on;
   SetPlaneKernelsPerRect(!on);
}

bool ScopeShortcuts()
{
   return g_scopeShortcuts.load();
}

void SetLiveAsyncBasis(bool on)
{
   g_liveAsyncBasis = on;
}

namespace {
struct DefaultSplat
{
   std::mutex mu;
   std::function<std::unique_ptr<SplatGpuHost>(std::string&)> make;
   std::unique_ptr<SplatGpuHost> host;
   std::string info;
   bool tried = false;
   static DefaultSplat& Get()
   {
      static DefaultSplat* d = new DefaultSplat;   // (never destroyed: a GPU host torn down at exit may hang a driver)
      return *d;
   }
};
} // namespace

void SetDefaultBlinkSplatGpu(std::function<std::unique_ptr<SplatGpuHost>(std::string& info)> make)
{
   DefaultSplat& d = DefaultSplat::Get();
   std::lock_guard<std::mutex> lock(d.mu);
   d.make = std::move(make);
   d.host.reset();
   d.info.clear();
   d.tried = false;
}

SplatGpuHost* DefaultBlinkSplatGpu()
{
   DefaultSplat& d = DefaultSplat::Get();
   std::lock_guard<std::mutex> lock(d.mu);
   if (!d.tried && d.make)
   {
      d.tried = true;
      const auto t = TimingClock::now();
      d.host = d.make(d.info);
      TimingLog("gpu.create-splat", TimingSince(t), d.info.c_str());
   }
   return d.host.get();
}

namespace {
struct DefaultLiveAccel
{
   std::mutex mu;
   std::function<std::unique_ptr<PlaneAccelerator>(std::string&)> make;
   std::unique_ptr<PlaneAccelerator> host;
   std::string info;
   bool tried = false;
   static DefaultLiveAccel& Get()
   {
      static DefaultLiveAccel* d = new DefaultLiveAccel;   // (never destroyed, as the splat's)
      return *d;
   }
};
} // namespace

void SetDefaultLiveWidefieldAccel(std::function<std::unique_ptr<PlaneAccelerator>(std::string& info)> make)
{
   DefaultLiveAccel& d = DefaultLiveAccel::Get();
   std::lock_guard<std::mutex> lock(d.mu);
   // (the scenes that hold the old host: forgotten with it)
   {
      MovieCache& cache = SharedMovieCache();
      std::lock_guard<std::mutex> cl(cache.mutex);
      cache.meanField.clear();
   }
   d.make = std::move(make);
   d.host.reset();
   d.info.clear();
   d.tried = false;
}

PlaneAccelerator* DefaultLiveWidefieldAccel()
{
   DefaultLiveAccel& d = DefaultLiveAccel::Get();
   std::lock_guard<std::mutex> lock(d.mu);
   if (!d.tried && d.make)
   {
      d.tried = true;
      const auto t = TimingClock::now();
      d.host = d.make(d.info);
      TimingLog("gpu.create-wf-live", TimingSince(t), d.info.c_str());
   }
   return d.host.get();
}

std::string DefaultBlinkSplatGpuInfo()
{
   DefaultSplat& d = DefaultSplat::Get();
   std::lock_guard<std::mutex> lock(d.mu);
   return d.info;
}

void SetBackgroundMapPrefetch(bool on)
{
   BgMapCache::Get().SetPrefetch(on);
}

void BackgroundMapPrefetchShutdown()
{
   BgMapCache::Get().Shutdown();
}

void ScopeMemoryReport(MemoryReport& r)
{
   AddPsfKernelMemory(r);
   AddFiducialMemory(r);
   r.Add("bg.maps", BgMapCache::Get().Bytes());
   r.Add("bg.finished", BgDoneMemo::Get().Bytes());
   MovieCache& c = SharedMovieCache();
   // (A movie in progress holds it: the viewer's WebGPU session between its begin and end.)
   std::unique_lock<std::mutex> lk(c.mutex, std::try_to_lock);
   if (!lk.owns_lock())
   {
      r.Add("(a movie in progress: its caches not read)", 0.0);
      return;
   }
   for (const auto& kv : c.meanField)
      if (kv.second)
      {
         kv.second->scene.AddMemory(r);
         AddPsfStackMemory(r, kv.second->psfCache);
      }
   // The core's dye-block cache, by owner (2026-11-27), and per dye.
   {
      double w[7] = {};
      isc::WorldMemoryOut(c.source.World(), w, 7);
      r.Add("world.dye-records", w[2]);
      r.Add("world.blinks-scheduled", w[3]);
      r.Add("world.blinks-persistent", w[4]);
      r.Add("world.clock-map-state", w[5]);
      r.Add("world.blocks", w[6]);
      if (TimingPrinting() && w[1] > 0)
         std::fprintf(stderr,
                      "ISC_MEMORY world: %.0f blocks, %.0f dyes; bytes per dye: records %.1f, scheduled blinks %.1f, "
                      "persistent blinks %.1f, clock-map state %.1f, blocks %.1f\n",
                      w[0], w[1], w[2] / w[1], w[3] / w[1], w[4] / w[1], w[5] / w[1], w[6] / w[1]);
   }
   double running = 0.0;
   for (const auto& kv : c.running)
      running += VectorBytes(kv.second.acc) + VectorBytes(kv.second.in) + VectorBytes(kv.second.key);
   r.Add("live.running-images", running);
#if !defined(__EMSCRIPTEN__)
   double ix = 0.0;
   for (const DyeIndex& d : c.dyeIndexes)
      for (const DyeIndex::Dyes& s : d.s)
         ix += VectorBytes(s.start) + VectorBytes(s.v);
   r.Add("dye-index", ix);
#endif
}

void DyeIndexPrefetchShutdown()
{
#if !defined(__EMSCRIPTEN__)
   DyeIndexPrefetch::Get().Shutdown();
#endif
}

bool FluorescenceMovie::Begin(const ScopeSpec& spec, bool gpuMode, std::string& err, PlaneAccelerator* accel,
                              LightHistory* history, const LightState* light)
{
   Impl& m = *impl_;
   m.t0 = std::chrono::steady_clock::now();
   m.spec = spec;
   m.gpuMode = gpuMode;
   m.accel = accel;
   if (!MakeScopeSetup(spec, m.S, err))
      return false;
   TimingLog("fl.make-setup", TimingSince(m.t0));
   const ScopeSetup& S = m.S;
   const double pixelNm = S.p.pixelSizeNm, um = pixelNm / 1000.0;
   m.zStage = ScopeSpecGet(spec, "z");
   auto tPhase = TimingClock::now();
#if defined(__EMSCRIPTEN__)
   // One thread: a second movie while a session is open (between its begin and
   // end) would wait for itself.
   if (!m.lock.owns_lock() && !m.lock.try_lock())
   {
      err = "another movie is being rendered in this process";
      return false;
   }
#else
   if (!m.lock.owns_lock())
      m.lock.lock();
#endif
   if (!ConfigureShared(m.cache, S.cf, err))
      return false;
   SampleSource& source = m.cache.source;
   m.cache.live = m.carry;
   TimingLog("fl.configure", TimingSince(tPhase));
   auto tGap = TimingClock::now();   // (the stretches between the named phases: fl.setup.*)

   // ---- groups: (structure, state) with their PSF and detected photons per frame ----
   struct Want { int s; bool pre; const StatePhysics* st; };
   std::vector<Want> wanted;
   for (int s = 0; s < static_cast<int>(S.labels.size()); ++s)
      for (bool pre : { false, true })
      {
         if (!S.Mounted(s))
            continue;
         const StatePhysics& st = pre ? S.labels[static_cast<size_t>(s)].pre : S.labels[static_cast<size_t>(s)].main;
         if (st.emits && st.detectedFraction >= kMinDetectedFraction && st.detectedPerSec > 0)
            wanted.push_back({ s, pre, &st });
      }
   // The beads' components whose PSF no group's kernel serves need one of their own (at most): a group's serves within
   // kFiducialKernelReuseNm when its z span covers the beads' (fid-psf-z-range-um).
   const bool groupSpanServes = ScopeSpecGet(spec, "psf-z-range-um") >= ScopeSpecGet(spec, "fid-psf-z-range-um");
   size_t ownKernels = 0;
   if (S.fidOn)
      for (const FiducialComponent& c : S.fidComps)
      {
         bool shared = false;
         if (groupSpanServes)
            for (const Want& w : wanted)
               shared = shared || std::fabs(KernelWavelengthNm(w.st->lambdaNm) - KernelWavelengthNm(c.lambdaNm)) <= kFiducialKernelReuseNm;
         ownKernels += shared ? 0 : 1;
      }
   SetPsfKernelMemoEntries(wanted.size() + 1 + ownKernels);
   m.groups.resize(wanted.size());
   for (size_t i = 0; i < wanted.size(); ++i)
   {
      Group& g = m.groups[i];
      g.structure = wanted[i].s;
      g.pre = wanted[i].pre;
      g.lambdaNm = KernelWavelengthNm(wanted[i].st->lambdaNm);
      g.sigmaPx = GaussianSigmaPx(g.lambdaNm, ScopeSpecGet(spec, "na"), pixelNm);
      g.detectedFraction = wanted[i].st->detectedFraction;
      g.detectedPerSec = wanted[i].st->detectedPerSec;
      g.perFrame = wanted[i].st->detectedPerSec * S.expSec;
      g.excitationPerSec = wanted[i].st->excitationPerSec;
      g.lifetimeSec = wanted[i].st->lifetimeSec;
      if (ActiveGroundTruth() && ActiveGroundTruth()->photons.opt.on)
      {
         const DyeData& dd = S.labels[static_cast<size_t>(g.structure)].eff.dye;
         Spectrum ex, em;
         std::string e;
         if (StateSpectra(g.pre ? dd.pre : dd.main, ex, em, e))
            g.colour.Mix(em, { &S.lp.dichroicT, &S.lp.emissionT, &S.lp.qe });
         g.colour.Finish();
      }
      for (const StatePhysics::LineShare& l : wanted[i].st->lineShares)
         g.shares.push_back({ l.nm, l.share });
   }
   auto groupOf = [&](int s, bool pre) -> int {
      for (size_t i = 0; i < m.groups.size(); ++i)
         if (m.groups[i].structure == s && m.groups[i].pre == pre)
            return static_cast<int>(i);
      return -1;
   };
   m.anyBlinks = false;
   for (int s : S.mounted)
      m.anyBlinks = m.anyBlinks || S.labels[static_cast<size_t>(s)].mode != MODE_WIDEFIELD;
   // The excitation geometry (Excitation.h; JS fluorescence.js): a dye
   // state's factor at its site in the FOV frame (the axis at the FOV centre),
   // none when it is 1 everywhere. The light-driven rates follow it too:
   //   dSTORM: its kinetic clock is its dose (the 405 nm return taken to fall
   //     off as the main line);
   //   PALM: its activation at spont + lin a + quad a^2, its blinks after it on
   //     the sample's time;
   //   DNA-PAINT: binding needs no light; bleaching by a photon budget
   //     (WideField, the PALM pre state): at a x the rate.
   // Every dye reads its clock from a clock map (spec/ALGORITHM.md "Exact light
   // history"): a host's (its light history and this movie's light) or, under a
   // shaped beam without one, the movie's own (the past start-sec under the
   // movie's light, then the movie: one record); the mean field per weight
   // entry of either (MapEntries). Neither: start-sec everywhere.
   // The CSLM pinhole: the scan's light kept for the sweep maps and the kernels, the emission at the setting's
   // uniform light (the kinetics keep the scan's mean through the clock map, made from the spec).
   m.pinhole = false;
   m.pinLight.reset();
   m.pinPass.clear();
   if (S.excite.Scan() && ScopePinholeRadiusUm(spec, 600) > 0)
   {
      m.pinhole = true;
      m.pinLight = S.excite.Spec().maps;
      ExcitationSpec u = S.excite.Spec();
      u.maps.reset();
      u.beams = BeamSet();
      u.profile = ILLUM_FLAT;
      u.bfp = 0;
      m.S.excite.Make(u);
      // One sweep map for every label: at the detected light's mean wavelength (the maps of the labels' radii differ
      // only within a radius of the scan's edges).
      double lam = 0, wsum = 0;
      for (const Group& g : m.groups)
      {
         lam += g.detectedPerSec * g.lambdaNm;
         wsum += g.detectedPerSec;
      }
      // (re-scanned M times: the camera's sweep of the pinhole's disk is a / M in the sample's units)
      m.pinSweepUm = ScopePinholeRadiusUm(spec, wsum > 0 ? lam / wsum : 640) / ScopeRescan(spec);
   }
   m.shaped = !S.excite.Uniform();
   const bool hostMap = history != nullptr && light != nullptr;
   m.axisX = (S.W - 1) / 2.0 * um;
   // (a window: the sensor's centre row, in the window's frame)
   m.axisY = S.window ? ((S.sensorH - 1) / 2.0 - S.rowY0) * um : (S.H - 1) / 2.0 * um;
   {
      const ExcitationSpec es = ScopeExcitationSpec(spec);
      // (The pivot at kExciteKeyPivot, the focus last: the plane factor's key leaves the focus out.)
      m.exciteKey = { static_cast<double>(es.profile), es.fwhmPct, es.fovSpanUm, es.bfp, es.na, es.nImm, es.nMed,
                      es.pivotUm, m.axisX, m.axisY, S.q.zRefUm };
      // A beam set: its program and beams (before the focus, which stays last).
      if (!es.beams.beams.empty())
      {
         const BeamSet& b = es.beams;
         // The first frame's index only under a phase drift: otherwise a state's light is its program index's
         // (ExciteFor), whatever frame the movie starts at, so a live producer's next frame finds its caches (the
         // background map, plane factors, mean-field scenes). The survey keys its base state itself (Survey).
         const bool drifts = b.driftTurnsPerSqrtSec > 0 || b.driftTurnsPerSec != 0;
         std::vector<double> k = { static_cast<double>(b.type), static_cast<double>(b.polarization),
                                   static_cast<double>(b.phases), static_cast<double>(b.angles),
                                   static_cast<double>(b.order), b.angle0Deg, b.phase0, b.driftTurnsPerSqrtSec,
                                   b.driftTurnsPerSec, es.fObjUm, es.lambdaRefNm, static_cast<double>(es.seed),
                                   es.expSec, drifts ? static_cast<double>(es.frame) : 0.0 };
         for (const Beam& bm : b.beams)
            for (int c = 0; c < kBeamColumns; ++c)
               k.push_back(BeamColumn(bm, c));
         // The phase matrix (none: nothing, the key as before): the pairs' differences.
         if (!b.pairPhaseDeg.empty())
         {
            k.push_back(-2.0);
            k.push_back(static_cast<double>(b.pairPhaseDeg.size()));
            k.insert(k.end(), b.pairPhaseDeg.begin(), b.pairPhaseDeg.end());
         }
         m.exciteKey.insert(m.exciteKey.end() - 1, k.begin(), k.end());
      }
      if (es.maps)
      {
         // The BFP light maps: their content (BfpLight::Hash: the equations, files, geometry and lines; the focus too
         // when the light depends on it).
         std::vector<double> k;
         AppendBeamKey(k, es);
         // CSLM: the exposure sets every frame's sweeps; a scan that never repeats over the frames makes each frame its
         // own light (its first frame's index, as a phase drift's).
         if (const ScanLight* sc = es.maps->Scan())
         {
            k.push_back(-3.0);
            k.push_back(es.expSec);
            // (a pinhole: the emission's light is the setting's, the frames' sweeps on the camera)
            k.push_back(ScanPeriodFrames(es.expSec, sc->Program().scanSec) == 0 && !m.pinhole ? static_cast<double>(es.frame)
                                                                                              : 0.0);
            k.push_back(m.pinhole ? ScopeSpecGet(spec, "cslm-pinhole-au") : 0.0);
         }
         m.exciteKey.insert(m.exciteKey.end() - 1, k.begin(), k.end());
      }
      m.varies = S.excite.Varies();
      m.driftsPhase = es.beams.driftTurnsPerSqrtSec > 0 || es.beams.driftTurnsPerSec != 0 || S.excite.PerFrameStates();
      m.period = S.excite.Period();
      // Every state's Excitation made here (ExciteFor memoizes lazily; frames render in parallel batches and the
      // beads' frame scale reads it per frame).
      if (m.varies)
         for (long st : m.PatternStates())
            m.ExciteFor(st);
   }
   m.map.reset();
   if (hostMap || m.shaped || m.pinhole)
   {
      tPhase = TimingClock::now();
      const double zLo = S.q.zHalfRangeUm > 0 ? S.q.zCullCentreUm - S.q.zHalfRangeUm : -1e3;
      const double zHi = S.q.zHalfRangeUm > 0 ? S.q.zCullCentreUm + S.q.zHalfRangeUm : 1e3;
      const double g = kMapMarginUm;
      double x0 = S.q.x0Um - g, y0 = S.q.y0Um - g, x1 = S.q.x1Um + g, y1 = S.q.y1Um + g;
      if (hostMap)
      {
         // A host's map over the box grown to whole um (2026-11-29): the same values wherever it is read (the box only
         // says which nodes are copied), and a field that creeps -- drift, a few nm a frame -- asks for the same map
         // frame after frame, so the history's memo answers and the mean field's entries on it stand. Every frame
         // under drift made the map, its entries and their weights again.
         x0 = std::floor(x0);
         y0 = std::floor(y0);
         x1 = std::ceil(x1);
         y1 = std::ceil(y1);
         m.map = history->BuildMap(spec, *light, x0, y0, x1, y1, zLo, zHi, err);
      }
      else
      {
         LightState own;
         if (!MakeLightState(spec, true, own, err))
            return false;
         GrowFieldStop(own, x0, y0, x1, y1);
         LightHistory past;
         past.Advance(S.t0Sec, own);
         m.map = past.BuildMap(spec, own, x0, y0, x1, y1, zLo, zHi, err);
      }
      if (!m.map)
         return false;
      TimingLog("fl.clock-map", TimingSince(tPhase), std::to_string(m.map->buffer.size()).c_str());
   }
   m.mapped = m.map != nullptr;

   // ---- blink mean-field frames (spec/ALGORITHM.md "Blink render regimes") ----
   // Decided before the events query from the expected ON emitters on the
   // reference clock: a frame that renders mean-field draws no events, and a
   // movie mean-field throughout queries none. Not for a map's light-driven
   // clock under drift (its weighted scene does not follow the drift; a GLOBAL
   // clock, the same everywhere, renders unweighted).
   m.fovArea = S.W * S.sensorH * um * um;
   m.windowArea = S.W * S.H * um * um;
   bool queryBlinks = false;
   const bool blinkMfPossible = S.blinkMeanFieldDensityPerUm2 < 1e9 || S.blinkMeanFieldMaxEmitters < 1e9;
   for (Group& g : m.groups)
   {
      const LabelPhysics& L = S.labels[static_cast<size_t>(g.structure)];
      if (g.pre || L.mode == MODE_WIDEFIELD)
         continue;
      g.mode = L.mode;
      if (blinkMfPossible && !(S.driftOn && !m.GlobalClock(g.structure)))
      {
         const double inf = std::numeric_limits<double>::infinity();
         const double focus = S.q.zCullCentreUm, slabHalf = S.meanFieldSlabNm / 2000;
         const double zMin = S.q.zHalfRangeUm > 0 ? focus - S.q.zHalfRangeUm : -inf;
         const double zMax = S.q.zHalfRangeUm > 0 ? focus + S.q.zHalfRangeUm : inf;
         // (counted over the whole sensor: a window switches as the whole movie does)
         const SampleQuery& Q = S.qWhole;
         const double ox = Q.originXUm, oy = Q.originYUm;
         const double sLo = std::max(zMin, focus - slabHalf), sHi = std::min(zMax, focus + slabHalf);
         g.nZ = m.cache.CountSlab(Q.x0Um, Q.y0Um, Q.x1Um, Q.y1Um, zMin, zMax, 1 << g.structure);
         g.nSlab = sHi > sLo ? m.cache.CountSlab(ox, oy, ox + S.W * um, oy + S.sensorH * um, sLo, sHi, 1 << g.structure) : 0;
         if (g.nZ < 0 || g.nSlab < 0)
         {
            err = "cell-field dye count failed";
            return false;
         }
         g.refClock = S.t0Sec;
         g.refRate = 1.0;
         if (m.mapped)
         {
            // At the FOV centre and the focal plane (the slab the switch counts).
            const MapClock& mc = m.map->s[static_cast<size_t>(g.structure)];
            std::vector<double> bd(mc.bound.size());
            double a = 0, b = 0;
            ClockPairAt(*m.map, g.structure, true, S.qWhole.originXUm + (S.W - 1) * um / 2,
                        S.qWhole.originYUm + (S.sensorH - 1) * um / 2, focus, a, b, bd.data());
            BlinkClockAt(mc, a, b, bd.data(), S.t0Sec, g.refClock, g.refRate, g.refSegs);
         }
         else
            m.LabelSegments(g.structure, g.refSegs);
         g.mfFrame.assign(static_cast<size_t>(S.N), 0);
         g.allMf = g.nZ > 0;
         for (long f = 0; f < S.N; ++f)
         {
            const double t = g.refClock + g.refRate * (f * S.expSec);
            const double on = BlinkPhotons(L.mode, 1.0, g.refSegs, t, g.refRate, S.expSec) / S.expSec;
            const bool mf = g.nZ > 0 && (g.nSlab * on / m.fovArea > S.blinkMeanFieldDensityPerUm2 ||
                                         g.nZ * on > S.blinkMeanFieldMaxEmitters);
            g.mfFrame[static_cast<size_t>(f)] = mf;
            g.anyMf = g.anyMf || mf;
            g.allMf = g.allMf && mf;
         }
      }
      queryBlinks = queryBlinks || !g.allMf;
   }

   // A ground truth's run that drops the frames, with WideField labels alone and no beads or slide (GroundTruth.h):
   // no image is read (no blink's footprint, no bead's), so it makes no PSF kernel, mean-field scene or continuous
   // light per frame; the dye list and density stacks come from the dyes' windows, rates and light (the same files;
   // 2026-11-04: a cold 128 px run in the viewer's module spent ~6 of its ~9 s on them).
   m.gtNoImages = ActiveGroundTruth() && ActiveGroundTruth()->framesUnused && ScopeSpecimen(spec) <= 1 &&
                  !(ScopeSpecGet(spec, "fid-density") > 0) && !m.groups.empty();
   for (const Group& g : m.groups)
      if (g.pre || S.labels[static_cast<size_t>(g.structure)].mode != MODE_WIDEFIELD)
         m.gtNoImages = false;
   // The photon arrivals of the dyes (PhotonArrivals.h): every continuous dye's windows, and the kernels their
   // photons' landing points are drawn from (also in a run that reads no image).
   const bool phDyes = ActiveGroundTruth() && ActiveGroundTruth()->photons.Wants(PhotonDye);

   // The PSF kernels compute while the blinks are queried (as the camera's
   // stack generation does); serially under Emscripten.
   std::string psfErr;
   bool psfOk = true, eventsOk = true;
   double psfSec = 0.0, eventsSec = 0.0;
   auto kernels = [&]() {
      const auto tk = TimingClock::now();
      for (Group& g : m.groups)
         if (!m.gtNoImages || phDyes)
      {
         if (psfOk && !ScopePsfKernel(spec, g.lambdaNm, g.kernel, psfErr))
            psfOk = false;
         // The CSLM pinhole: the kernel through it (every consumer reads it: blinks, mean field, per dye, beads).
         if (psfOk && m.pinhole)
            g.kernel = PinholeKernel(g.kernel, m.pinLight, ScopePinholeRadiusUm(spec, g.lambdaNm), g.shares, pixelNm,
                                     ScopeRescan(spec));
         // The splat's block sums only for a group that splats blinks (made here, before the frames' parallel loops;
         // a WideField label's mean field reads the planes alone; per-dye populations: below).
         const LabelPhysics& L = S.labels[static_cast<size_t>(g.structure)];
         if (psfOk && !g.pre && L.mode != MODE_WIDEFIELD && !g.allMf)
         {
            g.kernel.PrepareSplat();
            g.blinkKernel = WithHaloCut(g.kernel, ScopeSpecGet(spec, "psf-halo-cut"));
         }
         else if (psfOk)
            g.blinkKernel = g.kernel;
      }
      if (m.pinhole)
      {
         m.pinPass.assign(m.groups.size(), PinholePass());
         for (size_t i = 0; i < m.groups.size(); ++i)
            if (m.groups[i].kernel.valid)
               m.pinPass[i].Of(m.groups[i].kernel);
      }
      psfSec = TimingSince(tk);
   };
   std::vector<BlinkEvent> all;
   // The blinks under a clock map (JS mapEvents): every dye on its own clock (isc_events_in_map; a dye the light does
   // not reach emits nothing), each event's photons x its factor under a shaped beam. Without one: at start-sec.
   // (the kept ones moved down in place: a long movie's blinks are its largest list, 2026-11-20)
   double evMapSetSec = 0, evExciteSec = 0, evCore[11] = {};
   auto mapEvents = [&]() -> bool {
      std::vector<BlinkEvent> got;
      auto tPart = TimingClock::now();
      const bool mapOk = source.SetClockMap(&m.map->buffer);
      evMapSetSec = TimingSince(tPart);
      const bool ok = mapOk && source.EventsInMap(S.q, got);
      source.SetClockMap(nullptr);
      if (!ok)
         return false;
      isc::QueryTimesOut(evCore, 11);   // (this thread's last block walk: the events query's)
      tPart = TimingClock::now();
      size_t kept = 0;
      for (BlinkEvent& e : got)
      {
         const int gi = groupOf(e.structure, false);
         if (gi < 0)
            continue;
         if (m.shaped)
            e.excite = m.ExciteAt(m.groups[static_cast<size_t>(gi)].shares, e.xUm, e.yUm, e.zNm);
         got[kept++] = e;
      }
      got.resize(kept);
      if (all.empty())
         all.swap(got);
      else
         all.insert(all.end(), got.begin(), got.end());
      evExciteSec = TimingSince(tPart);
      return true;
   };
   auto queryEvents = [&]() { return m.map ? mapEvents() : source.Events(S.q, all); };
   TimingLog("fl.setup.before-events", TimingSince(tGap));
   tPhase = TimingClock::now();
#if defined(__EMSCRIPTEN__)
   kernels();
   const auto tEv = TimingClock::now();
   if (psfOk && queryBlinks)
      eventsOk = queryEvents();
   eventsSec = TimingSince(tEv);
#else
   std::thread psfThread(kernels);
   if (queryBlinks)
      eventsOk = queryEvents();
   eventsSec = TimingSince(tPhase);
   psfThread.join();
#endif
   TimingLog("fl.psf-kernels", psfSec, std::to_string(m.groups.size()).c_str());
   TimingLog("fl.events-query", eventsSec);
   tGap = TimingClock::now();
   if (queryBlinks && m.map)
   {
      // Where the query's time goes (2026-11-27): the map handed to the core, the core's query (its calls: 2 = the
      // row buffer was too small and the whole query ran twice), the rows as BlinkEvents, the factor per event; and
      // inside the core's block walk: finding the cells, the parallel prep (wall), the blocks' answers taken in order,
      // the rows written.
      const SampleSource::QueryTiming& qt = source.LastQuery();
      char extra[160];
      std::snprintf(extra, sizeof extra, "%ld events, %d calls", qt.events, qt.calls);
      TimingLog("fl.events-map-set", evMapSetSec);
      TimingLog("fl.events-core", qt.coreSec, extra);
      TimingLog("fl.events-rows", qt.rowsSec);
      TimingLog("fl.events-excite", evExciteSec);
      std::snprintf(extra, sizeof extra, "%.0f cells, %.0f blocks, %.0f prepped, %.0f forks", evCore[9], evCore[6],
                    evCore[7], evCore[8]);
      TimingLog("fl.events-core.walk", evCore[0], extra);
      std::snprintf(extra, sizeof extra, "%.0f cells' assets made", evCore[10]);
      TimingLog("fl.events-core.cells", evCore[1], extra);
      TimingLog("fl.events-core.generate", evCore[2]);
      TimingLog("fl.events-core.prep", evCore[3]);
      TimingLog("fl.events-core.take", evCore[4]);
      TimingLog("fl.events-core.rows", evCore[5]);
   }
   source.ReleaseBuffersOver(32u << 20);   // (a long movie's query rows: not kept beside its blinks)
   if (!psfOk)
   {
      err = psfErr;
      return false;
   }
   if (!eventsOk)
   {
      err = "cell-field event query failed";
      return false;
   }
   // The fiducial beads (JS fiducialBeads): after the dye groups' kernels, so a bead component can share them.
   m.fid.reset();
   if (S.fidOn)
   {
      const auto tFid = TimingClock::now();
      std::vector<double> rows;
      // (a window: every bead of the sensor -- a bead's halo reaches across the field)
      if (!source.Fiducials(S.qWhole.x0Um, S.qWhole.y0Um, S.qWhole.x1Um, S.qWhole.y1Um, rows))
      {
         err = "fiducial query failed";
         return false;
      }
      // Every bead, at any depth (the dyes' cut, z-range-um, is the CellField's): beyond its PSF stack a bead is a
      // growing blur or not drawn (fid-far-defocus; imaging/BeadMovie.h kBeadFarFadeUm).
      std::unique_ptr<FiducialMovie> FM(new FiducialMovie());
      FM->type = S.fidType;
      FM->expSec = S.expSec;
      FM->N = S.N;
      std::vector<const double*> sites;
      for (size_t i = 0; i + ISC_FIDUCIAL_STRIDE <= rows.size(); i += ISC_FIDUCIAL_STRIDE)
         sites.push_back(&rows[i]);
      FM->sites = sites.size();
      // When each bead's decay starts: the movie's start-sec, or under a host's light history the bead's past light
      // (LightPastAt, from its dose there: seconds of the light now where that light reaches, exact while the light's
      // spectrum stays the same, ample for hours of half-time; seconds at excitation 1 where it does not, as seconds of
      // its own excitation now: the bead's a), plus the frames between the history's now and the movie's start-sec (a
      // render-ahead batch after queued frames: the map's clocks run on to it as well).
      std::vector<LightPast> pasts;
      double ahead = 0.0;
      if (history && light)
      {
         ahead = std::max(0.0, S.t0Sec - history->T());
         std::vector<double> xy(2 * sites.size()), dose, doseOther, rate;
         for (size_t i = 0; i < sites.size(); ++i)
         {
            xy[2 * i] = sites[i][3];
            xy[2 * i + 1] = sites[i][4];
         }
         double peak = 0.0;
         history->DosesAt(*light, xy, dose, doseOther, rate, peak);
         pasts.resize(sites.size());
         for (size_t i = 0; i < sites.size(); ++i)
            pasts[i] = LightPastAt(dose[i], doseOther[i], rate[i], peak, S.excite.F());
      }
      // site k's start for an excitation a > 0 now
      auto T0 = [&](size_t k, double a) {
         return pasts.empty() ? S.t0Sec : pasts[k].sec + (pasts[k].exc > 0 ? pasts[k].exc / a : 0.0) + ahead;
      };
      const bool clumpsAsOne = ScopeSpecGet(spec, "fid-clumps-as-one") != 0;
      for (const FiducialComponent& c : S.fidComps)
      {
         FiducialMovieComponent F;
         double maxRate = 0.0;
         for (size_t i = 0, j; i < sites.size(); i = j)
         {
            // A clump (its beads share their address, consecutive) is drawn as one bead (fid-clumps-as-one, the user's
            // choice, 2026-10-30; Quality Exhaustive: each bead): a sphere of the beads' volume, d = (sum d^3)^(1/3), at
            // their centre of mass, with their summed light (gold too: its scatter is not by volume), its bleaching and
            // start the light-weighted means.
            for (j = i + 1; clumpsAsOne && j < sites.size() && sites[j][0] == sites[i][0] && sites[j][1] == sites[i][1] &&
                            sites[j][2] == sites[i][2]; ++j) {}
            FiducialBeadSite e{ 0, 0, 0, 0, 0, 0, 0 };
            double vol = 0.0;
            for (size_t k = i; k < j; ++k)
            {
               const double* b = sites[k];
               const double xUm = b[3] - S.q.originXUm, yUm = b[4] - S.q.originYUm, zNm = (b[5] - S.q.zRefUm) * 1000.0;
               const double a = m.shaped ? (m.varies ? m.MeanExciteAt(c.lineShares, xUm, yUm, zNm)
                                                     : m.ExciteAt(c.lineShares, xUm, yUm, zNm))
                                         : 1.0,
                            rate = BeadRatePerSec(c, b[6]) * a;
               if (!(rate > 0))
                  continue;
               if (j - i == 1)
               {
                  e = { xUm, yUm, zNm, b[6], rate, c.bleachPerSec * a, T0(k, a) };
                  break;
               }
               const double v = b[6] * b[6] * b[6];
               e.xUm += v * xUm;
               e.yUm += v * yUm;
               e.zNm += v * zNm;
               vol += v;
               e.rate += rate;
               e.lambda += rate * c.bleachPerSec * a;
               e.t0Sec += rate * T0(k, a);
            }
            if (!(e.rate > 0))
               continue;
            if (j - i > 1)
            {
               e.xUm /= vol;
               e.yUm /= vol;
               e.zNm /= vol;
               e.d = std::cbrt(vol);
               e.lambda /= e.rate;
               e.t0Sec /= e.rate;
            }
            F.beads.push_back(e);
            maxRate = std::max(maxRate, e.rate);
         }
         if (F.beads.empty() || maxRate * S.expSec < kFiducialMinPhotons)
            continue;
         F.c = c;
         F.lambdaNm = KernelWavelengthNm(c.lambdaNm);
         double best = std::numeric_limits<double>::infinity();
         for (const Group& g : m.groups)
         {
            const double dl = std::fabs(g.lambdaNm - F.lambdaNm);
            if (groupSpanServes && g.kernel.valid && dl <= kFiducialKernelReuseNm && dl < best)
            {
               best = dl;
               F.kernel = g.kernel;
            }
         }
         if (!F.kernel.valid)
         {
            PsfGeneratorRequest fr;
            psfErr.clear();
            const bool diffraction = FiducialPsfRequest(spec, F.lambdaNm, fr, psfErr);
            if (diffraction ? !ComputePsfKernelCache(fr, F.kernel, psfErr) : !psfErr.empty())
            {
               err = psfErr;
               return false;
            }
            // (the pinhole's, as the groups': a borrowed kernel is one already)
            if (m.pinhole)
               F.kernel = PinholeKernel(F.kernel, m.pinLight, ScopePinholeRadiusUm(spec, F.lambdaNm), c.lineShares,
                                        pixelNm, ScopeRescan(spec));
         }
         F.sigmaPx = GaussianSigmaPx(F.lambdaNm, ScopeSpecGet(spec, "na"), pixelNm);
         if (F.kernel.valid)
         {
            F.kernel.PrepareSplat();   // the bead splats read the block sums in parallel bands
            F.B = BeadKernelFor(F.kernel, pixelNm);
            // The halo: the point PSF at the component's wavelength over a window twice the FOV, one sample per pixel.
            // (Not through a CSLM pinhole: it passes nothing that far from the spot, and the halo would rescale the
            // kernel's window to the open PSF's share; no far Gaussian either: beyond the stack the pass is ~1/z^2.)
            if (m.pinhole)
            {
               FM->comps.push_back(std::move(F));
               continue;
            }
            PsfGeneratorRequest hr;
            if (!ScopePsfRequest(spec, F.lambdaNm, hr, psfErr))
            {
               err = psfErr;
               return false;
            }
            hr.nz = F.kernel.nz;   // the bead kernel's planes (BeadKernel::Splat takes a halo of as many)
            hr.zStepNm = F.kernel.zStepNm;
            hr.oversampling = 1;
            hr.kernelHalfWidthPx = BeadHaloHalfWidthPx(S.W, S.sensorH, pixelNm,
                                                       F.kernel.halfWidthOversampled / std::max(1, F.kernel.oversampling));
            const auto tHalo = TimingClock::now();
            if (!BeadHaloFor(hr, F.halo, psfErr))
            {
               err = psfErr;
               return false;
            }
            TimingLog("fl.fiducials-halo", TimingSince(tHalo));
            // Beyond the span: a Gaussian growing with |dz| from the edge planes' spread (imaging/BeadMovie.h kBeadFarFadeUm).
            const double edgeUm = (F.kernel.nz - 1) / 2.0 * F.kernel.zStepNm / 1000.0;
            if (ScopeSpecGet(spec, "fid-far-defocus") != 0 && F.kernel.nz > 1 && edgeUm > 0)
               for (int s = 0; s < 2; ++s)
                  F.farSigmaPxPerUm[s] = F.halo->SigmaPx(F.kernel.NearestZIndex(s ? edgeUm : -edgeUm)) / edgeUm;
         }
         FM->comps.push_back(std::move(F));
      }
      FM->sec = TimingSince(tFid);
      TimingLog("fl.fiducials-setup", FM->sec);
      m.fid = std::move(FM);
      // A pattern stepping with the frame: each bead's frame x the frame's pattern over the beams' incoherent sum,
      // both averaged over the bead's volume (Pattern::BallMean, the user's choice 2026-10-31: a bead wider than a
      // fringe is never dark; its rate and bleaching run on the mean).
      if (m.varies && m.fid)
         m.fid->frameScale = [&m](long f, const FiducialMovieComponent& c, const FiducialBeadSite& e) {
            const double r = std::max(0.0, e.d) / 2000.0;
            const Excitation& ex = m.ExciteFor(m.StateOf(f));
            const double x = e.xUm - m.axisX, y = e.yUm - m.axisY, z = e.zNm / 1000.0 + m.S.q.zRefUm;
            const double dc = ex.DcAtBall(x, y, z, r, c.c.lineShares);
            return dc > 0 ? ex.AtBall(x, y, z, r, c.c.lineShares) / dc : 0.0;
         };
   }
   // The binned blink regime (its kernel spectra are made on first use).
   const bool binnedPossible = S.blinkBinnedDensityPerUm2 < 1e9 || S.blinkBinnedMaxEmitters < 1e9;
   for (Group& g : m.groups)
      if (!g.pre && binnedPossible)
         g.binned.Setup(g.blinkKernel.valid ? &g.blinkKernel : nullptr, g.sigmaPx, S.W, S.H, S.blinkBinnedUpscale);
   TimingLog("fl.setup.after-events", TimingSince(tGap));
   tPhase = TimingClock::now();
   m.eventCount = 0;
   for (const BlinkEvent& e : all)
      if (groupOf(e.structure, false) >= 0)
         ++m.eventCount;
   m.byGroup.assign(m.groups.size(), {});
   m.buckets.assign(m.groups.size(), {});
   for (size_t gi = 0; gi < m.groups.size(); ++gi)
   {
      // (a main group's structure has a group: the blinks kept above, in their order)
      if (!m.groups[gi].pre)
         for (const BlinkEvent& e : all)
            if (e.structure == m.groups[gi].structure && groupOf(e.structure, false) >= 0)
               m.byGroup[gi].push_back(e);
      m.buckets[gi] = BucketEventsByFrame(m.byGroup[gi], S.N);
   }
   std::vector<BlinkEvent>().swap(all);
   TimingLog("fl.events-sort", TimingSince(tPhase), std::to_string(m.eventCount).c_str());

   // ---- continuous populations ----
   // Counted from the structure's dyes (every dye has the window from t = 0):
   // nZ in the query rect and z range, nSlab in the FOV within the focal slab.
   const double inf = std::numeric_limits<double>::infinity();
   const double focus = S.q.zCullCentreUm, slabHalf = S.meanFieldSlabNm / 2000;
   m.fovArea = S.W * S.sensorH * um * um;
   const double zMin = S.q.zHalfRangeUm > 0 ? focus - S.q.zHalfRangeUm : -inf;
   const double zMax = S.q.zHalfRangeUm > 0 ? focus + S.q.zHalfRangeUm : inf;
   m.pops.clear();
   tPhase = TimingClock::now();
   for (int s = 0; s < static_cast<int>(S.labels.size()); ++s)
   {
      if (!S.Mounted(s))
         continue;
      const LabelPhysics& L = S.labels[static_cast<size_t>(s)];
      std::vector<int> states;
      if (L.mode == MODE_WIDEFIELD)
         states.push_back(ISC_STATE_ALWAYS_ON);
      if (L.mode == MODE_DSTORM && L.initialOnSec > 0)
         states.push_back(ISC_STATE_INITIAL_ON);
      if (L.mode == MODE_PALM && L.preState)
         states.push_back(ISC_STATE_PRE);
      if (states.empty())
         continue;
      // (over the whole sensor: a window switches as the whole movie does)
      const SampleQuery& Q = S.qWhole;
      const double ox = Q.originXUm, oy = Q.originYUm;
      const long nZ = m.cache.CountSlab(Q.x0Um, Q.y0Um, Q.x1Um, Q.y1Um, zMin, zMax, 1 << s);
      const double sLo = std::max(zMin, focus - slabHalf), sHi = std::min(zMax, focus + slabHalf);
      const long nSlab = sHi > sLo ? m.cache.CountSlab(ox, oy, ox + S.W * um, oy + S.sensorH * um, sLo, sHi, 1 << s) : 0;
      if (nZ < 0 || nSlab < 0)
      {
         err = "cell-field dye count failed";
         return false;
      }
      for (int state : states)
      {
         const bool pre = state == ISC_STATE_PRE;
         const int gi = groupOf(s, pre);
         if (gi < 0 || !nZ)
            continue;
         const StatePhysics& st = pre ? L.pre : L.main;
         Population p;
         p.structure = s;
         p.state = state;
         p.group = static_cast<size_t>(gi);
         if (state == ISC_STATE_ALWAYS_ON)
         {
            p.budget = L.photonBudget;
            p.lambda = p.budget > 0 ? st.emissionPerSec / p.budget : 0;
         }
         else if (state == ISC_STATE_INITIAL_ON)
            p.lambda = 1 / L.initialOnSec;
         else
         {
            p.budget = L.prePhotonBudget;
            p.lambda = L.kActPerSec + (p.budget > 0 ? st.emissionPerSec / p.budget : 0);
         }
         p.emissionPerSec = st.emissionPerSec;
         p.rate = st.detectedPerSec;
         p.nZ = nZ;
         p.nSlab = nSlab;
         // A map: each epoch's decay rate, and the share of the dyes the light reaches, their survival.
         p.nZLit = nZ;
         p.meanLight = m.varies && ScopeSpecGet(spec, "sim-frame-pattern-continuous") == 0 &&
                       (state == ISC_STATE_INITIAL_ON || state == ISC_STATE_PRE);
         if (m.mapped)
         {
            p.lam = EpochLambdas(m.map->s[static_cast<size_t>(s)], S.labels, s, state);
            m.Survey(p, zMin, zMax);
         }
         m.pops.push_back(std::move(p));
      }
   }
   // The per-dye windows in frames (fetched once, for every population that
   // needs them): a dye with a photon budget bleaches at aux x budget /
   // emission rate.
   TimingLog("fl.dye-counts", TimingSince(tPhase));
   tPhase = TimingClock::now();
   std::vector<BlinkEvent> windows;
   std::vector<double> windowClock;   // (a map) each window's dye's clock and rate
   bool haveWindows = false;
   for (Population& p : m.pops)
   {
      p.meanFieldAt0 = m.IsMeanField(p, 0);
      p.needWindows = !m.IsMeanField(p, S.N - 1);
      // A host's map where no dye is likely still in the state (Survey: the initial ON's ends, long gone after a few
      // seconds of light): no windows, no query.
      if (p.needWindows && p.surveyed && static_cast<double>(p.nZLit) * p.meanSurvival < kWindowAliveMin)
         p.needWindows = false;
   }
   for (Population& p : m.pops)
   {
      if (!p.needWindows)
         continue;   // mean-field to the end (or no dye left): no windows needed
      if (!m.gtNoImages)
         m.groups[p.group].kernel.PrepareSplat();   // (per-dye frames splat its dyes)
      if (m.map)
      {
         // The map's windows in T (the initial ON ends on its dye's dose, the pre state at its activation; a DOSE dye
         // the light does not reach is frozen: dark), a photon budget's end where the dye's bleach hazard reaches its
         // draw (the core's, from the map's bleach fields).
         if (!haveWindows)
         {
            const auto tq = TimingClock::now();
            // Only the structures whose populations need windows (2026-11-13: by the nucleus edge, where the pores fall
            // under the per-dye limit, every live frame fetched the mean-field microtubules' 2.1 M windows and used none:
            // 1-3 s a frame in the viewer); the ground truth's dye list reads every structure's.
            int32_t mask = 0;
            for (const Population& q : m.pops)
               if (q.needWindows)
                  mask |= int32_t(1) << q.structure;
            if (const GroundTruth* gt = ActiveGroundTruth())
               if (gt->dyeList || phDyes)
                  mask = -1;
            if (!ScopeShortcuts())
               mask = -1;
            const bool ok = source.SetClockMap(&m.map->buffer) && source.ContinuousInMap(S.q, windows, &windowClock, mask);
            source.SetClockMap(nullptr);
            TimingLog("fl.windows-query", TimingSince(tq), std::to_string(windows.size()).c_str());
            if (!ok)
            {
               err = "cell-field window query failed";
               return false;
            }
            haveWindows = true;
         }
         const Group& g = m.groups[p.group];
         const bool dose = m.map->s[static_cast<size_t>(p.structure)].mode == ISC_CLOCK_DOSE;
         for (size_t wi = 0; wi < windows.size(); ++wi)
         {
            const BlinkEvent& e = windows[wi];
            if (e.structure != p.structure || e.state != p.state)
               continue;
            if (dose && !(windowClock[2 * wi + 1] > 0))
               continue;   // frozen: no light
            const double a = !m.shaped ? 1.0
                             : p.meanLight ? m.MeanExciteAt(g.shares, e.xUm, e.yUm, e.zNm)
                                           : m.ExciteAt(g.shares, e.xUm, e.yUm, e.zNm);
            if (!(a > 0))
               continue;
            if (e.tEnd > 0)
            {
               BlinkEvent w = e;
               w.brightness = 1;
               w.excite = a;
               p.wins.push_back(w);
            }
         }
         continue;
      }
      if (!haveWindows)
      {
         if (!source.Continuous(S.q, windows))
         {
            err = "cell-field window query failed";
            return false;
         }
         haveWindows = true;
      }
      for (const BlinkEvent& e : windows)
      {
         if (e.structure != p.structure || e.state != p.state)
            continue;
         const double tq = S.q.tSec;
         double tEndSec = (e.tEnd - S.q.frameIndex) * S.expSec + tq;   // back to seconds (Continuous mapped it)
         if (p.budget > 0)
            tEndSec = std::min(tEndSec, e.aux * p.budget / p.emissionPerSec);   // the photon budget used up
         const double b = (tEndSec - tq) / S.expSec;
         if (b > 0)
         {
            BlinkEvent w = e;
            w.tStart = (0 - tq) / S.expSec;
            w.tEnd = b;
            p.wins.push_back(w);
         }
      }
   }
   TimingLog("fl.windows", TimingSince(tPhase), std::to_string(windows.size()).c_str());
   tGap = TimingClock::now();
   // The ground truth's continuous dyes (GroundTruth.h): every population's windows, the mean-field ones' too (fetched
   // for the list only), each dye's window in the sample's time, its rate at its excitation and its photons over this
   // movie.
   if (GroundTruth* gt = ActiveGroundTruth())
   {
      const double um = S.p.pixelSizeNm / 1000.0;
      gt->GrowBox(S.q.x0Um, S.q.y0Um, S.q.x1Um, S.q.y1Um,
                  S.q.zHalfRangeUm > 0 ? S.q.zCullCentreUm - S.q.zHalfRangeUm : S.q.zCullCentreUm - 3.5,
                  S.q.zHalfRangeUm > 0 ? S.q.zCullCentreUm + S.q.zHalfRangeUm : S.q.zCullCentreUm + 3.5);
      (void)um;
      PhotonSink& ps = gt->photons;
      if (ps.opt.on)
      {
         ps.width = S.W;
         ps.height = S.sensorH ? S.sensorH : S.H;
         ps.pixelUm = S.p.pixelSizeNm / 1000.0;
         if (gt->window.frames)
            ps.framesOf += S.N;
      }
      if ((gt->dyeList || phDyes) && !m.pops.empty())
      {
         const auto sec = [&](double fr) { return S.q.tSec + (fr - S.q.frameIndex) * S.expSec; };
         const double t0 = S.t0Sec, t1 = S.t0Sec + S.N * S.expSec;
         // The photon arrivals of one continuous dye over the movie (PhotonArrivals.h): a train per frame of its
         // window, each photon placed by its frame's drift and focus through the PSF plane there.
         const long phBase = gt->frameBase;
         const uint32_t phSeed = PhotonSeed(S.seed) ^ 0x434F4E54u;
         std::vector<std::vector<Photon>> phLocal(phDyes ? static_cast<size_t>(S.N) : 0);
         std::vector<double> phTimes;
         double phExp = 0, phSat = 0;
         long phSince = 0;
         const auto dyePhotons = [&](const BlinkEvent& e, const Population& p, const Group& g, double a, double tOn,
                                     double tOff) {
            if (!ps.Active() || !(g.excitationPerSec > 0))
               return;
            const double w0 = std::max(t0, tOn), w1 = std::min(t1, tOff);
            if (!(w1 > w0))
               return;
            const double pd = PhotonRound(g.detectedPerSec / g.excitationPerSec), tau = g.lifetimeSec;
            const uint32_t key = PhotonEmitterKey(e.id, e.structure, e.state);
            const bool ab = ps.opt.antibunch;
            const double xPx = e.xUm * 1000.0 / S.p.pixelSizeNm, yPx = e.yUm * 1000.0 / S.p.pixelSizeNm;
            int zLast = -1;
            std::shared_ptr<const PsfSampler::Table> table;
            const auto place = [&](PhotonRng& u) {
               for (double t : phTimes)
               {
                  const long f = std::max(0L, std::min(S.N - 1, static_cast<long>(std::floor((t - t0) / S.expSec))));
                  double dx = 0, dy = 0, zf = m.zStage;
                  if (S.driftOn)
                  {
                     dx = S.drift[static_cast<size_t>(f)].x / S.p.pixelSizeNm;
                     dy = S.drift[static_cast<size_t>(f)].y / S.p.pixelSizeNm;
                     zf -= S.drift[static_cast<size_t>(f)].z / 1000.0;
                  }
                  double ox = 0, oy = 0;
                  if (g.kernel.valid)
                  {
                     const int z = g.kernel.NearestZIndex(e.zNm / 1000.0 - zf);
                     if (z != zLast || !table)
                     {
                        table = ps.sampler.For(g.kernel, z);
                        zLast = z;
                     }
                     if (!table)
                        continue;
                     table->Draw(u, ox, oy);
                  }
                  else
                     PsfSampler::Gaussian(g.sigmaPx, u, ox, oy);
                  const uint16_t nm = g.colour.Draw(u.Uniform());
                  ps.Add(phLocal[static_cast<size_t>(f)], t, xPx + dx + ox, yPx + dy + oy, gt->window.rowY0, PhotonDye,
                         e.id, nm);
               }
            };
            // A train per frame (as a blink's: the list is the same however a recording is cut into movies -- a live
            // sample's runs, a movie frame by frame), at that frame's light under a pattern stepping with the frame.
            const bool stepping = m.varies && !p.meanLight;
            if (!stepping && !(a > 0))
               return;
            const long fa = std::max(0L, static_cast<long>(std::floor((w0 - t0) / S.expSec)));
            const long fb = std::min(S.N - 1, static_cast<long>(std::floor((w1 - t0) / S.expSec)));
            for (long f = fa; f <= fb; ++f)
            {
               const double s0 = std::max(w0, t0 + f * S.expSec), s1 = std::min(w1, t0 + (f + 1) * S.expSec);
               if (!(s1 > s0))
                  continue;
               const double af = !stepping ? a : a > 0 ? m.ExciteAtFrame(f, g.shares, e.xUm, e.yUm, e.zNm) : 0.0;
               if (!(af > 0))
                  continue;
               PhotonRng u(phSeed, static_cast<uint32_t>(phBase + f), key);
               phTimes.clear();
               const double kx = PhotonRound(g.excitationPerSec * af);   // (single precision: as a blink's)
               EmitterTrain(u, s0, s1, kx, pd, tau, ab, phTimes);
               phExp += p.rate * af * (s1 - s0);
               phSat += (p.rate * af - EmitterRate(kx, pd, tau, ab)) * (s1 - s0);
               place(u);
            }
            if (++phSince >= 4096)
            {
               // (the limit, checked as the dyes go: a refused list stops here)
               ps.saturated += phSat;
               ps.Expect(PhotonDye, phExp);
               phExp = phSat = 0;
               phSince = 0;
            }
         };
         const auto phFlush = [&]() {
            if (!phDyes)
               return;
            ps.saturated += phSat;
            ps.Expect(PhotonDye, phExp);
            phExp = phSat = 0;
            phSince = 0;
            for (long f = 0; f < S.N; ++f)
               if (!phLocal[static_cast<size_t>(f)].empty())
               {
                  ps.Take(phBase + f, std::move(phLocal[static_cast<size_t>(f)]));
                  phLocal[static_cast<size_t>(f)].clear();
               }
         };
         const auto addDyes = [&](const std::vector<BlinkEvent>& windows, const std::vector<double>& windowClock) {
         for (const Population& p : m.pops)
         {
            if (p.state == ISC_STATE_BLINK)
               continue;
            const Group& g = m.groups[p.group];
            const GroundTruth::Label lab = GroundTruthLabel(S, g);
            const int label = gt->LabelOf(lab);
            const bool dose = m.map && m.map->s[static_cast<size_t>(p.structure)].mode == ISC_CLOCK_DOSE;
            for (size_t wi = 0; wi < windows.size(); ++wi)
            {
               const BlinkEvent& e = windows[wi];
               if (e.structure != p.structure || e.state != p.state)
                  continue;
               if (!gt->window.Owns(e.yUm * 1000.0 / S.p.pixelSizeNm))
                  continue;   // (a strip's: another strip's dye)
               GroundTruth::Dye d;
               d.label = label;
               d.id = e.id;
               d.structure = e.structure;
               d.state = e.state;
               d.xUm = e.xUm + S.q.originXUm;
               d.yUm = e.yUm + S.q.originYUm;
               d.zUm = e.zNm / 1000.0 + S.q.zRefUm;
               double a = !m.shaped ? 1.0
                          : p.meanLight ? m.MeanExciteAt(g.shares, e.xUm, e.yUm, e.zNm)
                                        : m.ExciteAt(g.shares, e.xUm, e.yUm, e.zNm);
               if (dose && !(windowClock[2 * wi + 1] > 0))
                  a = 0;   // frozen: no light reaches it
               d.tOnSec = sec(e.tStart);
               d.tOffSec = sec(e.tEnd);
               if (!m.map && p.budget > 0)
                  d.tOffSec = std::min(d.tOffSec, e.aux * p.budget / p.emissionPerSec);   // its photon budget used up
               if (!(d.tOffSec > t0))
                  continue;   // over before the movie
               d.photonsPerSec = p.rate * std::max(0.0, a);
               d.detectedTotal = d.photonsPerSec * std::max(0.0, std::min(t1, d.tOffSec) - std::max(t0, d.tOnSec));
               d.emittedTotal = d.detectedTotal * lab.emittedPerDetected;
               if (phDyes)
                  dyePhotons(e, p, g, a, d.tOnSec, d.tOffSec);
               if (gt->dyeList)
                  gt->AddDye(d);
            }
         }
         phFlush();
         };
         if (haveWindows)
            addDyes(windows, windowClock);
         else
         {
            // The mean-field populations fetch no windows: fetched here for the list only, in strips along x (the
            // core keeps a dye when x0 <= x < x1: shared edges, each dye once), each strip's let go before the next
            // (4 M dyes by a nucleus: the rows, the windows and their clocks at once took the viewer's heap past 4 GB).
            const double stripUm = 2.0;
            const long strips = std::max(1L, static_cast<long>(std::ceil((S.q.x1Um - S.q.x0Um) / stripUm)));
            SampleQuery sq = S.q;
            std::vector<BlinkEvent> part;
            std::vector<double> partClock;
            for (long k = 0; k < strips; ++k)
            {
               sq.x0Um = k == 0 ? S.q.x0Um : sq.x1Um;
               sq.x1Um = k + 1 == strips ? S.q.x1Um : S.q.x0Um + (k + 1) * stripUm;
               part.clear();
               partClock.clear();
               bool ok;
               if (m.map)
               {
                  ok = source.SetClockMap(&m.map->buffer) && source.ContinuousInMap(sq, part, &partClock);
                  source.SetClockMap(nullptr);
               }
               else
                  ok = source.Continuous(sq, part);
               if (!ok)
               {
                  err = "cell-field window query failed";
                  return false;
               }
               addDyes(part, partClock);
            }
            source.ReleaseBuffers();
         }
      }
   }
   // The blink populations of the groups with mean-field frames.
   for (size_t gi = 0; gi < m.groups.size(); ++gi)
   {
      const Group& g = m.groups[gi];
      if (!g.anyMf)
         continue;
      Population p;
      p.structure = g.structure;
      p.state = ISC_STATE_BLINK;
      p.group = gi;
      p.rate = g.detectedPerSec;
      p.nZ = g.nZ;
      p.nZLit = g.nZ;
      p.nSlab = g.nSlab;
      p.mode = g.mode;
      p.blinkSegs = g.refSegs;
      p.blinkClock = g.refClock;
      p.blinkRate = g.refRate;
      p.meanFieldAt0 = true;
      m.pops.push_back(std::move(p));
   }
   // The mean-field images of the populations that start mean-field.
   m.sceneQueue.clear();
   for (Population& p : m.pops)
      if (p.meanFieldAt0 && !(m.gtNoImages && !m.fid))
      {
         if (!m.BuildMeanField(p, err))
            return false;
         // (A weighted scene's images wait for the GPU only when its basis was made for it: deferred; a CPU scene's,
         // a structured pattern's, are made.)
         if (gpuMode)
            for (size_t j = 0; j < p.mf.size(); ++j)
               if (p.mf[j].slot->gpuMode && (!p.weighted || p.mf[j].deferred))
                  m.sceneQueue.push_back({ &p, j });
      }
   m.imagerPerFrame = 0;
   for (size_t s = 0; s < S.labels.size(); ++s)
      if (S.Mounted(static_cast<int>(s)))
         m.imagerPerFrame = m.imagerPerFrame + S.labels[s].ImagerBackgroundPerPxPerSec(um);
   m.imagerPerFrame *= S.expSec;
   if (m.pinhole)
   {
      // The CSLM pinhole: each free imager's column through the pinhole, sum over the chamber's heights of its pass at
      // their defocus (PinholePass::Integral; the label's main kernel), at the movie's focus.
      const double zf = ScopeSpecGet(spec, "focus-um") + m.zStage, H0 = S.lp.chamberHeightUm;
      m.imagerPerFrame = 0;
      for (size_t s = 0; s < S.labels.size(); ++s)
         if (S.Mounted(static_cast<int>(s)) && S.labels[s].ImagerPerPxPerUmPerSec(um) > 0)
         {
            const int gi = groupOf(static_cast<int>(s), false);
            const PinholePass none;
            const PinholePass& pp = gi >= 0 && static_cast<size_t>(gi) < m.pinPass.size() ? m.pinPass[static_cast<size_t>(gi)] : none;
            m.imagerPerFrame += S.labels[s].ImagerPerPxPerUmPerSec(um) * pp.Integral(-zf, H0 - zf) * S.expSec;
         }
   }
   m.bg = S.p.backgroundPhotons + m.imagerPerFrame;
   // A shaped excitation: the background per pixel -- the flat background x
   // the beam's footprint on the coverslip (no field factor; it includes
   // stray light), plus each DNA-PAINT label's free imager x the excitation's
   // column integral over the chamber (epi: its height; HILO: the sheet;
   // TIRF: ~ the decay depth).
   m.bgMap.clear();
   m.imagerMean = m.imagerPerFrame;
   if (m.shaped)
   {
      m.bgMap.resize(static_cast<size_t>(S.W) * S.H);
      if (m.varies)
         m.bgIm.assign(static_cast<size_t>(S.W) * S.H, 0.0f);
      const double H0 = S.lp.chamberHeightUm;
      std::vector<const LabelPhysics*> imagers;
      for (size_t s = 0; s < S.labels.size(); ++s)
         if (S.Mounted(static_cast<int>(s)) && S.labels[s].ImagerPerPxPerUmPerSec(um) > 0)
            imagers.push_back(&S.labels[s]);
      std::vector<ExcitationShares> imagerShares;
      for (const LabelPhysics* L : imagers)
      {
         ExcitationShares sh;
         for (const StatePhysics::LineShare& l : L->main.lineShares)
            sh.push_back({ l.nm, l.share });
         imagerShares.push_back(sh);
      }
      // The map at the grid's foci around this one, blended (BlendedBgSlice).
      BgJob job;
      job.es = ScopeExcitationSpec(spec);
      job.W = S.W;
      job.H = S.H;
      if (S.window)
      {
         job.rowY0 = S.rowY0;
         job.sensorH = S.sensorH;
      }
      job.um = um;
      job.axisX = m.axisX;
      job.axisY = m.axisY;
      job.H0 = H0;
      job.expSec = S.expSec;
      job.backgroundPhotons = S.p.backgroundPhotons;
      for (size_t i = 0; i < imagers.size(); ++i)
         job.sources.push_back({ imagers[i]->ImagerPerPxPerUmPerSec(um), imagerShares[i] });
      const ExcitationSpec& es = job.es;
      job.key = { static_cast<double>(es.profile), es.fwhmPct, es.fovSpanUm, es.bfp, es.na, es.nImm, es.nMed,
                  m.axisX, m.axisY, static_cast<double>(S.W), static_cast<double>(S.H), um, H0, S.expSec,
                  S.p.backgroundPhotons };
      AppendBeamKey(job.key, es);
      for (size_t i = 11; i + 1 < m.exciteKey.size(); ++i)   // a beam set's program and beams (none: nothing)
         job.key.push_back(m.exciteKey[i]);
      for (const ImagerSource& src : job.sources)
      {
         job.key.push_back(src.rate);
         for (const ExcitationLine& l : src.shares)
         {
            job.key.push_back(l.nm);
            job.key.push_back(l.share);
         }
      }
      if (S.window)   // (a window's slice: the sensor's grid, its rows)
      {
         job.key.push_back(-1.0);
         job.key.push_back(job.rowY0);
         job.key.push_back(job.sensorH);
      }
      // The finished map of the last jobs (2026-11-27): a live frame at an unchanged light and focus blended the two
      // grid slices and summed the imager again, every pixel on the calling thread (~10 ms at 1024 px). The same
      // numbers: the map is a function of the job's key, the focus and what is kept (bgIm under a varying pattern).
      std::vector<double> doneKey = job.key;
      doneKey.push_back(job.es.pivotUm);
      doneKey.push_back(m.varies ? 1.0 : 0.0);
      const auto tBg = TimingClock::now();
      if (!BgDoneMemo::Get().Take(doneKey, m.bgMap, m.bgIm, m.imagerMean))
      {
         std::vector<double> im, lat;
         BlendedBgSlice(job, im, lat);
         const size_t n = static_cast<size_t>(S.W) * S.H;
         double sum = 0.0;
         for (size_t k = 0; k < n; ++k)
         {
            sum += im[k];
            m.bgMap[k] = static_cast<float>(lat[k] + im[k]);
            if (m.varies)
               m.bgIm[k] = static_cast<float>(im[k]);
         }
         m.imagerMean = sum / (S.W * S.H);
         BgDoneMemo::Get().Put(std::move(doneKey), m.bgMap, m.bgIm, m.imagerMean);
      }
      TimingLog("fl.bg-blend", TimingSince(tBg));
   }
   // The fluorescent slide (imaging/SlideImage.h): per excitation geometry (a set of line shares) the layer's collected light, the
   // background's imager model over the layer's thickness (a slice of its focus grid at rate 1, BlendedBgSlice), and
   // each pixel's excitation at kSlideNodes heights (one in epi: the same at every height); per dye its unbleached
   // photons; under a light history each pixel's past light (LightPastAt: seconds of the light now where it reaches,
   // seconds at excitation 1 where it does not; DosesAt on a 0.25 um grid, bilinear: the history's lattice), then the
   // frames between the history's now and start-sec at each height's own excitation.
   m.slide.reset();
   if (!S.slideComps.empty())
   {
      const auto tSlide = TimingClock::now();
      std::unique_ptr<SlideMovie> SM(new SlideMovie());
      SM->W = S.W;
      SM->H = S.H;
      SM->expSec = S.expSec;
      SM->t0Sec = S.t0Sec;
      const size_t n = static_cast<size_t>(S.W) * S.H;
      const double Hl = S.slideThicknessUm;
      const bool oneNode = !m.shaped || (!S.excite.Tilted() && !S.excite.Tirf());
      std::vector<std::vector<double>> maps;   // per geometry: photons per pixel per second at rate 1 per um
      auto same = [](const ExcitationShares& a, const ExcitationShares& b) {
         if (a.size() != b.size())
            return false;
         for (size_t i = 0; i < a.size(); ++i)
            if (a[i].nm != b[i].nm || a[i].share != b[i].share)
               return false;
         return true;
      };
      for (const SlideComponent& c : S.slideComps)
      {
         size_t g = 0;
         while (g < SM->geos.size() && !same(SM->geos[g].shares, c.lineShares))
            ++g;
         if (g == SM->geos.size())
         {
            SlideMovie::Geometry G;
            G.shares = c.lineShares;
            std::vector<double> map(n, Hl);   // a uniform beam: the column
            if (m.pinhole)
            {
               // The CSLM pinhole: the layer's column through it (its pass over the layer's heights at their defocus),
               // the kernel at the dye's wavelength through the pinhole.
               PsfKernelCache K;
               std::string kErr;
               PinholePass pp;
               if (ScopePsfKernel(spec, KernelWavelengthNm(c.lambdaNm), K, kErr) && K.valid)
                  pp.Of(PinholeKernel(K, m.pinLight, ScopePinholeRadiusUm(spec, c.lambdaNm), c.lineShares, pixelNm,
                                      ScopeRescan(spec)));
               const double zf = ScopeSpecGet(spec, "focus-um") + m.zStage;
               map.assign(n, pp.Integral(-zf, Hl - zf));
            }
            if (m.shaped)
            {
               BgJob job;
               job.es = ScopeExcitationSpec(spec);
               job.W = S.W;
               job.H = S.H;
               if (S.window)
               {
                  job.rowY0 = S.rowY0;
                  job.sensorH = S.sensorH;
               }
               job.um = um;
               job.axisX = m.axisX;
               job.axisY = m.axisY;
               job.H0 = Hl;
               job.expSec = 1.0;
               job.sources.push_back({ 1.0, c.lineShares });
               job.nodesPerScale = kSlideNodesPerScale;
               const ExcitationSpec& es = job.es;
               job.key = { static_cast<double>(es.profile), es.fwhmPct, es.fovSpanUm, es.bfp, es.na, es.nImm, es.nMed,
                           m.axisX, m.axisY, static_cast<double>(S.W), static_cast<double>(S.H), um, Hl, 1.0, 0.0,
                           kSlideNodesPerScale, 1.0 };
               AppendBeamKey(job.key, es);
               for (const ExcitationLine& l : c.lineShares)
               {
                  job.key.push_back(l.nm);
                  job.key.push_back(l.share);
               }
               if (S.window)
               {
                  job.key.push_back(-1.0);
                  job.key.push_back(job.rowY0);
                  job.key.push_back(job.sensorH);
               }
               std::vector<double> lat;
               BlendedBgSlice(job, map, lat);
            }
            // The heights: TIRF's within 10 decay lengths of the glass, else the whole layer.
            double zTop = Hl;
            if (S.excite.Tirf())
            {
               double d = 0.0;
               for (const ExcitationLine& l : c.lineShares)
                  d = std::max(d, S.excite.DecayUm(l.nm));
               zTop = std::min(Hl, 10.0 * d);
            }
            G.nodes = oneNode ? 1 : kSlideNodes;
            G.a.assign(static_cast<size_t>(G.nodes) * n, 1.0f);
            if (m.shaped)
               ParallelFor(S.H, [&](unsigned y) {
                  for (unsigned x = 0; x < S.W; ++x)
                     for (int j = 0; j < G.nodes; ++j)
                     {
                        const double z = oneNode ? Hl / 2 : (j + 0.5) / G.nodes * zTop;
                        // (the mean light: a pattern's fringes are the frame's, SlideFringes)
                        G.a[static_cast<size_t>(j) * n + static_cast<size_t>(y) * S.W + x] =
                           static_cast<float>(m.MeanExciteAt(G.shares, x * um, y * um, (z - S.q.zRefUm) * 1000.0));
                     }
               });
            SM->geos.push_back(std::move(G));
            SM->zTop.push_back(zTop);
            SM->lambdaNm.push_back(c.lambdaNm);
            maps.push_back(std::move(map));
         }
         SlideMovie::Comp C;
         C.c = c;
         C.geo = g;
         C.base.resize(n);
         for (size_t k = 0; k < n; ++k)
            C.base[k] = static_cast<float>(c.perPxUmSec * maps[g][k] * S.expSec);
         SM->comps.push_back(std::move(C));
      }
      // A structured pattern: the fringes over the layer per pattern state (SlideFringes), each height's through the
      // PSF at its defocus -- the kernel at the geometry's first dye's wavelength (ScopePsfRequest, memoized), the
      // Gaussian PSF's OTF without one.
      // (The BFP light maps: the slide under their cycle mean, no fringes per frame: a limit.)
      if (S.excite.Patterned() && !S.excite.Mapped())
      {
         for (size_t g = 0; g < SM->geos.size(); ++g)
         {
            PsfKernelCache K;
            PsfGeneratorRequest req;
            std::string psfErr;
            if (ScopePsfRequest(spec, SM->lambdaNm[g], req, psfErr))
               ComputePsfKernelCache(req, K, psfErr);
            SM->kernels.push_back(K);
         }
         // (The fringes themselves per batch of frames, Render: at most kSlideFringeStates kept.)
      }
      if (history && light)
      {
         // The grid: 0.25 um nodes over the FOV (world um), one beyond its far edges.
         const double h = 0.25, x0 = S.q.originXUm, y0 = S.q.originYUm;
         const int nx = static_cast<int>(std::ceil((S.W - 1) * um / h)) + 2;
         const int ny = static_cast<int>(std::ceil((S.H - 1) * um / h)) + 2;
         std::vector<double> xy(static_cast<size_t>(nx) * ny * 2), dose, doseOther, rate;
         for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i)
            {
               xy[2 * (static_cast<size_t>(j) * nx + i)] = x0 + i * h;
               xy[2 * (static_cast<size_t>(j) * nx + i) + 1] = y0 + j * h;
            }
         double peak = 0.0;
         history->DosesAt(*light, xy, dose, doseOther, rate, peak);
         SM->t0Sec = std::max(0.0, S.t0Sec - history->T());
         if (peak > 0)   // dark now: nothing shows, no past needed
         {
            std::vector<double> sec(dose.size()), exc(dose.size());
            for (size_t k = 0; k < dose.size(); ++k)
            {
               const LightPast lp = LightPastAt(dose[k], doseOther[k], rate[k], peak, S.excite.F());
               sec[k] = lp.sec;
               exc[k] = lp.exc;
            }
            auto Lerp = [&](const std::vector<double>& v, double u, double w) {
               const int i = std::min(nx - 2, static_cast<int>(u)), j = std::min(ny - 2, static_cast<int>(w));
               const double fu = u - i, fw = w - j;
               auto V = [&](int a, int b) { return v[static_cast<size_t>(b) * nx + a]; };
               return (1 - fw) * ((1 - fu) * V(i, j) + fu * V(i + 1, j)) + fw * ((1 - fu) * V(i, j + 1) + fu * V(i + 1, j + 1));
            };
            SM->pastSec.resize(n);
            SM->pastExc.resize(n);
            for (unsigned y = 0; y < S.H; ++y)
               for (unsigned x = 0; x < S.W; ++x)
               {
                  const double u = x * um / h, w = y * um / h;
                  SM->pastSec[static_cast<size_t>(y) * S.W + x] = static_cast<float>(Lerp(sec, u, w));
                  SM->pastExc[static_cast<size_t>(y) * S.W + x] = static_cast<float>(Lerp(exc, u, w));
               }
         }
      }
      m.slide = std::move(SM);
      TimingLog("fl.slide-setup", TimingSince(tSlide));
   }
   m.tt.reset();
   if (!S.ttComps.empty() && !m.BuildTestTarget(err))
      return false;
   TimingLog("fl.setup.after-windows", TimingSince(tGap));
   m.setupSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - m.t0).count();
   TimingLog("fl.setup", m.setupSec);
   return true;
}

bool FluorescenceMovie::HasPopulations() const
{
   return !impl_->pops.empty();
}

int FluorescenceMovie::MeanFieldScenes() const
{
   return static_cast<int>(impl_->sceneQueue.size());
}

PlaneConvolution& FluorescenceMovie::MeanFieldScene(int i)
{
   const auto& q = impl_->sceneQueue[static_cast<size_t>(i)];
   return q.first->mf[q.second].slot->scene;
}

bool FluorescenceMovie::SetMeanFieldImages(int i, std::vector<std::vector<float>>& images)
{
   Impl& m = *impl_;
   if (i < 0 || i >= static_cast<int>(m.sceneQueue.size()))
      return false;
   Population& p = *m.sceneQueue[static_cast<size_t>(i)].first;
   const size_t j = m.sceneQueue[static_cast<size_t>(i)].second;
   if (!p.mf[j].slot->scene.SetImages(images))
      return false;
   m.TakeImage(p, j);
   return true;
}

void FluorescenceMovie::ComputeCpuImages()
{
   Impl& m = *impl_;
   for (const auto& q : m.sceneQueue)
   {
      MeanFieldNode& nd = q.first->mf[q.second];
      if (!nd.image.empty())
         continue;
      nd.slot->scene.ComputeCpuImages();
      m.TakeImage(*q.first, q.second);
   }
}

FluorescenceSimplePlan FluorescenceMovie::SimplePlan() const
{
   const Impl& m = *impl_;
   FluorescenceSimplePlan sp;
   // The blink groups: the main groups of the blinking labels (a WideField
   // label's main group only lights its population), in Render's order.
   size_t blinks = 0;
   sp.populations = !m.pops.empty() || (m.fid && !m.fid->comps.empty()) || m.slide || m.tt;   // the beads, slide, chrome
   for (size_t gi = 0; gi < m.groups.size(); ++gi)
   {
      const Group& g = m.groups[gi];
      if (g.pre || m.S.labels[static_cast<size_t>(g.structure)].mode == MODE_WIDEFIELD)
         continue;
      FluorescenceSimpleGroup sg;
      sg.kernel = g.blinkKernel.valid ? &g.blinkKernel : nullptr;
      sg.photonsPerBlink = g.perFrame;
      sg.minPhotons = m.S.blinkMinPhotons;
      sg.sigmaPx = g.sigmaPx;
      sg.events = &m.byGroup[gi];
      // Frames whose blinks are binned or mean-field come from Render too.
      sg.splatFrame.assign(static_cast<size_t>(std::max(0L, m.S.N)), 1);
      for (long f = 0; f < m.S.N; ++f)
         if (!m.SplatFrame(gi, f))
         {
            sg.splatFrame[static_cast<size_t>(f)] = 0;
            sp.populations = true;
         }
      blinks += m.byGroup[gi].size();
      sp.groups.push_back(std::move(sg));
   }
   if (sp.groups.empty() || blinks != m.eventCount || m.varies || m.pinhole)
      return FluorescenceSimplePlan();   // no blinks, blinks of another group (none should be), a pattern per frame or a
                                         // pinhole's sweep map
   sp.ok = true;
   sp.backgroundPhotons = m.bg;
   sp.backgroundMap = m.bgMap.empty() ? nullptr : &m.bgMap;
   return sp;
}

bool FluorescenceMovie::Render(const std::function<bool(long, const std::vector<uint16_t>&)>& onFrame,
                               ScopeMovieInfo& info, std::string& err, const ScopeProgress* progress,
                               const FluorescenceFrameOptions* options)
{
   Impl& m = *impl_;
   const FluorescenceFrameOptions none;
   const FluorescenceFrameOptions& opt = options ? *options : none;
   const ScopeSetup& S = m.S;
   // Drift (the spec's; a host's own hooks win): the sample moved by d, the
   // focal plane dz lower in it.
   const bool drift = S.driftOn && !opt.driftPx;
   auto zAt = [&](long f) {
      const double z = opt.zStageUm ? opt.zStageUm(f) : m.zStage;
      return drift ? z - S.drift[static_cast<size_t>(f)].z / 1000.0 : z;
   };
   auto zBaseAt = [&](long f) { return opt.zStageUm ? opt.zStageUm(f) : m.zStage; };
   if (drift)
      m.driftGrid = DriftFocusGrid::For(S.driftRange);
   const unsigned W = S.W, H = S.H;
   const long N = S.N;
   const size_t n = static_cast<size_t>(W) * H;
   const double pixelNm = S.p.pixelSizeNm;
   for (Population& p : m.pops)
      if (p.meanFieldAt0)
         for (size_t j = 0; j < p.mf.size(); ++j)
            if (p.mf[j].image.empty())
            {
               p.mf[j].slot->scene.ComputeCpuImages();   // GPU mode with no images handed over
               m.TakeImage(p, j);
            }
   (void)err;
   info.width = W;
   info.height = H;
   info.frames = N;
   info.patternStates.clear();
   if (S.excite.Patterned())
      for (long f = 0; f < N; ++f)
      {
         const PatternState& ps = m.ExciteFor(m.StateOf(f)).State();
         info.patternStates.push_back(ps.light.angle);
         info.patternStates.push_back(ps.light.phase);
         info.patternStates.push_back(ps.rotDeg);
      }
   info.blinks = m.eventCount;
   info.dyes = 0;
   for (const Population& p : m.pops)
      if (p.state != ISC_STATE_BLINK)
         info.dyes += p.nZ;
   info.halfTimeSec = std::numeric_limits<double>::infinity();
   info.querySec = m.setupSec;
   {
      auto O = [&](const char* k) { return ScopeSpecGet(m.spec, k); };
      std::string d;
      char b[512];
      std::snprintf(b, sizeof b,
                    "insiliscope modality=Fluorescence seed=%ld world_seed=%u x=%g y=%g z=%g size=%u pixel_nm=%g "
                    "exposure_ms=%g start_sec=%g frames=%ld focus_um=%g lasers=",
                    S.seed, S.cf.seed, O("x"), O("y"), O("z"), W, pixelNm, S.expSec * 1000, S.t0Sec, N, O("focus-um"));
      d = b;
      if (S.sensorH != W)
      {
         // A non-square FOV (a square one's description is as before; a window's: the sensor's).
         const size_t at = d.find(" pixel_nm=");
         std::snprintf(b, sizeof b, " height=%u", S.sensorH);
         d.insert(at, b);
      }
      for (size_t l = 0; l < S.lp.lasers.size(); ++l)
      {
         std::snprintf(b, sizeof b, "%s%g:%g", l ? "," : "", S.lp.lasers[l].nm, S.lp.lasers[l].kWPerCm2);
         d += b;
      }
      d += " dichroic=" + std::string(DichroicIds()[static_cast<size_t>(O("dichroic"))]);
      for (size_t s = 0; s < S.labels.size(); ++s)
      {
         if (!S.Mounted(static_cast<int>(s)))
            continue;
         const LabelPhysics& L = S.labels[s];
         std::snprintf(b, sizeof b, " label%zu=%s:%s:%.4g%%:kact=%.4g", s, L.off ? "None" : L.eff.dye.id, DyeModeNames()[static_cast<size_t>(L.mode)].c_str(),
                       100 * L.label[ISC_LABEL_DENSITY], L.kActPerSec);
         d += b;
      }
      for (const Group& g : m.groups)
      {
         std::snprintf(b, sizeof b, " group=%d:%s:%gnm:%.4g_photons_per_frame:%.4g_detected", g.structure,
                       g.pre ? "pre" : "main", g.lambdaNm, g.perFrame, g.detectedFraction);
         d += b;
      }
      std::snprintf(b, sizeof b, " illum=%s:bfp=%.4g:F=%.4g:depth_nm=%.4g",
                    IlluminationRegimeNames()[static_cast<size_t>(S.excite.Regime())].c_str(), S.excite.U(),
                    S.excite.F(), S.excite.DepthNm(!m.groups.empty() && !m.groups[0].shares.empty() ? m.groups[0].shares[0].nm : 640));
      d += b;
      std::snprintf(b, sizeof b, " imager_per_px_per_frame=%.4g psf=%s", m.imagerMean,
                    !m.groups.empty() && m.groups[0].kernel.valid ? "GibsonLanniZernike" : "Gaussian");
      d += b;
      if (m.fid)
      {
         std::snprintf(b, sizeof b, " fiducials=%s:%zu_beads", FiducialTypeIds()[static_cast<size_t>(m.fid->type)].c_str(),
                       m.fid->sites);
         d += b;
         for (const FiducialMovieComponent& F : m.fid->comps)
         {
            double mean = 0;
            for (const FiducialBeadSite& e : F.beads)
               mean += e.rate / F.beads.size();
            std::snprintf(b, sizeof b, ":%s:%gnm:%.4g_photons_per_sec", F.c.id.c_str(), F.lambdaNm, mean);
            d += b;
         }
      }
      if (m.slide)
      {
         std::snprintf(b, sizeof b, " slide=%gum", S.slideThicknessUm);
         d += b;
         for (const SlideMovie::Comp& C : m.slide->comps)
         {
            double mean = 0;
            for (float v : C.base)
               mean += v / C.base.size();
            std::snprintf(b, sizeof b, ":%s:%gnm:%.4g_photons_per_px_per_frame:%.4g_bleach_per_sec", C.c.id.c_str(),
                          C.c.lambdaNm, mean, C.c.bleachPerSec);
            d += b;
         }
      }
      if (S.driftOn)
      {
         const DriftSettings& ds = S.p.drift;
         std::snprintf(b, sizeof b, " drift_xy_speed=%g drift_z_speed=%g drift_angle=%g drift_z_direction=%d "
                       "drift_angle_wander=%g drift_z_angle_wander=%g "
                       "drift_speed_wander=%g drift_wander_time=%g drift_xy_rms=%g drift_z_rms=%g",
                       ds.xySpeedNmPerSec, ds.zSpeedNmPerSec, ds.xyAngleDeg, ds.zDirection, ds.angleWanderDeg,
                       ds.zAngleWanderDeg, ds.speedWanderPct,
                       ds.wanderTimeSec, ds.xyNmPerSqrtSec, ds.zNmPerSqrtSec);
         d += b;
      }
      info.description = d;
   }
   DriftInfo(S, info);

   // The noise maps only when the movie applies the noise (a host with
   // onPhotons adds its own: a live frame skips building three maps).
   // A host that drops the frames (GroundTruth::framesUnused, the viewer's Save): no noise, frames of zeros.
   const bool noPixels = !opt.onPhotons && ActiveGroundTruth() && ActiveGroundTruth()->framesUnused;
   std::shared_ptr<const NoiseSetup> noisePtr;
   // (hostAdu: a host with its own noise whose GPU-splatted frames take it on the GPU, FluorescenceFrameOptions::
   // HostNoise: the maps are needed there)
   const bool hostAdu = opt.onPhotons && opt.hostNoise.onAdu && !opt.populationsOnly && !ActiveGroundTruth() &&
                        DefaultBlinkSplatGpu();
   if ((!opt.onPhotons || hostAdu) && !noPixels)
      noisePtr = SharedNoise(S.seed, W, H, S.sensorH, S.rowY0, S.window, S.p);
   const CameraNoiseParams cam = S.p.Camera();
   TimingSum tBlinks, tPops, tNoise, tWrite;
   double tFid = 0;   // the beads' part of tPops
   const unsigned long spawns0 = ParallelForSpawns().load();
   // Frames are independent but for the per-dye populations' running images:
   // the blinks and the noise of a batch of frames are made on all cores
   // (serial under Emscripten), the continuous populations in frame order.
#if defined(__EMSCRIPTEN__)
   // One frame at a time, but a batch of frames (up to 32, ~32 MB of photons) per call when the blink splat and the
   // noise run on the viewer's WebGPU (cli/gpu_js_backend.cpp): each call waits for its read-back, ~5-10 ms
   // (2026-11-24). The frames do not depend on the batch (natively it is 32 or more).
   long batch = 1;
   if (noisePtr && !ActiveGroundTruth() && DefaultBlinkSplatGpu())
      batch = std::max(1L, std::min(32L, static_cast<long>((size_t(32) << 20) / std::max<size_t>(1, 4 * n))));
#else
   const long batch = std::max(32L, 4L * static_cast<long>(std::thread::hardware_concurrency()));
#endif
   const size_t slots = static_cast<size_t>(std::min(batch, std::max(N, 1L)));
   std::vector<std::vector<uint16_t>> adu(slots);
   std::vector<std::vector<float>> photons(slots);
   std::vector<std::vector<BlinkEvent>> fe(slots);
   std::vector<long> frameBlinks(slots);
   std::vector<char> frameBinned(slots), frameMf(slots);
   long blinks = 0, binnedFrames = 0;
   // The ground truth (GroundTruth.h): each frame's blinks per group as drawn (and whether binned), kept for the
   // frame's rows after its continuous light is in.
   GroundTruth* const gt = ActiveGroundTruth();
   std::vector<std::vector<std::vector<BlinkEvent>>> gtEv(gt ? slots : 0);
   std::vector<std::vector<char>> gtBin(gt ? slots : 0);
   std::vector<int> gtLabel;
   // per slot: its frame's light but the blinks and beads (the background, then the continuous light added as to the
   // frame: the offset under each blink; was the frame less its blinks drawn again alone and its beads, 2026-11-04)
   std::vector<std::vector<float>> gtOther(gt ? slots : 0);
   std::vector<std::vector<float>> gtScratch;   // one per thread chunk
   // A bead's footprint, kept while the focus and drift stay (its halo reaches across the camera).
   struct GtBeadFp { double zf = std::numeric_limits<double>::quiet_NaN(), dx = 0, dy = 0; SparseFootprint fp; };
   std::vector<std::vector<GtBeadFp>> gtBeadFp;
   const long gtBase = gt ? gt->frameBase : 0;
   const size_t gtEmFrom = gt ? gt->emitters.size() : 0;
   // The photon arrivals (PhotonArrivals.h): per slot the frame's background before anything else is added.
   PhotonSink* const ps = gt && gt->photons.opt.on ? &gt->photons : nullptr;
   const uint32_t phSeed = PhotonSeed(S.seed);
   std::vector<std::vector<float>> phBg(ps ? slots : 0);
   std::vector<float> phTerm;
   if (ps)
   {
      // The wavelengths of the light with no emitter: mixes of its parts' detected spectra.
      const std::vector<const Spectrum*> path = { &S.lp.dichroicT, &S.lp.emissionT, &S.lp.qe };
      m.phBgColour = WavelengthSampler();
      m.phSlideColour = WavelengthSampler();
      m.phBeadColour = WavelengthSampler();
      const double um = pixelNm / 1000.0;
      for (size_t s = 0; s < S.labels.size(); ++s)
         if (S.Mounted(static_cast<int>(s)))
         {
            Spectrum ex, em;
            std::string e;
            const double w = S.labels[s].ImagerBackgroundPerPxPerSec(um) * S.expSec;
            if (w > 0 && StateSpectra(S.labels[s].eff.dye.main, ex, em, e))
               m.phBgColour.Mix(em, path, w);
         }
      // (the flat background has no spectrum of its own: white light through the path)
      m.phBgColour.Mix(Spectrum(static_cast<size_t>(kSpectraGridN), 1.0), path, S.p.backgroundPhotons);
      auto emOf = [&](const std::string& id) -> const Spectrum* {
         for (const std::string& t : FiducialTypeIds())
         {
            const FiducialTypeData& T = FiducialTypeAt(IndexOf(FiducialTypeIds(), t));
            for (int ci = 0; ci < T.componentCount; ++ci)
               if (id == FiducialComponentAt(T.firstComponent + ci).id)
                  return SpectrumByKey(FiducialComponentAt(T.firstComponent + ci).em);
         }
         return nullptr;
      };
      if (m.slide)
         for (const SlideMovie::Comp& C : m.slide->comps)
         {
            double mean = 0;
            for (float v : C.base)
               mean += v;
            Spectrum ex, em;
            std::string e;
            const int di = IndexOf(DyeIds(), C.c.id);
            if (const Spectrum* sp = emOf(C.c.id))
               m.phSlideColour.Mix(*sp, path, mean);
            else if (di >= 0 && StateSpectra(DyeAt(di).main, ex, em, e))
               m.phSlideColour.Mix(em, path, mean);
            else
               m.phSlideColour.MixLine(C.c.lambdaNm, mean);
         }
      if (m.fid)
         for (const FiducialMovieComponent& F : m.fid->comps)
         {
            double rate = 0;
            for (const FiducialBeadSite& e : F.beads)
               rate += e.rate;
            if (const Spectrum* sp = emOf(F.c.id))
               m.phBeadColour.Mix(*sp, path, rate);
            else
               m.phBeadColour.MixLine(F.lambdaNm, rate);   // (gold's scatter: the laser line)
         }
      m.phBgColour.Finish();
      m.phSlideColour.Finish();
      m.phBeadColour.Finish();
   }
   // One term of a frame's light with no emitter (an expected image, or a constant per pixel), as photons: the rows
   // this window owns, in bands on threads.
   auto phPixels = [&](long f, const float* image, double flat, uint32_t salt, PhotonSource src,
                       const WavelengthSampler* colour) {
      if (!ps || !ps->Wants(src))
         return;
      unsigned r0 = 0, r1 = H;
      while (r0 < H && !gt->window.Owns(r0))
         ++r0;
      while (r1 > r0 && !gt->window.Owns(r1 - 1))
         --r1;
      if (r1 <= r0)
         return;
      double mean = 0;
      if (image)
         for (size_t i = static_cast<size_t>(r0) * W; i < static_cast<size_t>(r1) * W; ++i)
            mean += image[i] > 0 ? image[i] : 0;
      else
         mean = flat * (r1 - r0) * W;
      if (!ps->Expect(src, mean))
         return;
      const unsigned bands = std::min(16u, r1 - r0);
      std::vector<std::vector<Photon>> parts(bands);
      const double tf = S.t0Sec + f * S.expSec;
      ParallelFor(bands, [&](unsigned b) {
         const unsigned a0 = r0 + (r1 - r0) * b / bands, a1 = r0 + (r1 - r0) * (b + 1) / bands;
         if (image)
            PixelPhotons(*ps, image, W, a0, a1, gt->window.rowY0, phSeed, static_cast<uint32_t>(gtBase + f), salt, tf,
                         S.expSec, 1.0, src, colour, parts[b]);
         else
            FlatPhotons(*ps, flat, W, a0, a1, gt->window.rowY0, phSeed, static_cast<uint32_t>(gtBase + f), salt, tf,
                        S.expSec, src, parts[b]);
      });
      for (unsigned b = 1; b < bands; ++b)
         parts[0].insert(parts[0].end(), parts[b].begin(), parts[b].end());
      ps->Take(gtBase + f, std::move(parts[0]));
   };
   if (gt)
   {
      gt->width = W;
      gt->height = H;
      gt->pixelNm = pixelNm;
      for (const Group& g : m.groups)
         gtLabel.push_back(gt->LabelOf(GroundTruthLabel(S, g)));
      if (m.fid)
         for (const FiducialMovieComponent& c : m.fid->comps)
            gtBeadFp.emplace_back(c.beads.size());
   }
   RenderExtras into;
   into.accumulate = true;
   // The continuous populations' per-dye splats run frame by frame: in bands
   // of rows on all cores (the same pixels as serial, RenderPhotonImage).
   into.parallel = true;
   RenderExtras blinkInto = into;   // the blinks also see the host's illumination field
   blinkInto.minPhotons = m.S.blinkMinPhotons;   // and skip the dim ones (the continuous dyes keep every one)
   const bool shaped = opt.illumField && opt.illumField->size() == n;
   if (shaped)
      blinkInto.illumField = opt.illumField;
#if !ISC_PARALLEL_THREADS
   const long cores = 1;
#elif defined(__EMSCRIPTEN__)
   // (the viewer's threaded module, 2026-11-29: a live frame's blinks in bands of rows on its threads, as natively;
   // the same pixels -- it splatted them on one)
   const long cores = std::max(1L, static_cast<long>(HardwareThreads()));
#else
   const long cores = std::max(1L, static_cast<long>(std::thread::hardware_concurrency()));
#endif
   const bool popsOnly = opt.populationsOnly && opt.onPhotons;
   // The blink splat and the camera noise on the GPU (the viewer's WebGPU, SetDefaultBlinkSplatGpu; a movie
   // that applies its own noise, without the ground truth): each frame's splatted blinks of the groups with a
   // diffraction kernel (up to SplatGpuHost::kMaxKernels) go as emitter records, the rest of its light is drawn here as
   // before and goes along as the frame's extra image (no blinks: the noise alone). Frames within float32 rounding of
   // the CPU's.
   SplatGpuHost* gpuSplat = nullptr;
   std::vector<int> gpuKernelOf(m.groups.size(), -1);
   if (noisePtr && !gt && !m.pinhole)   // (a CSLM pinhole: the frame's sweep map over every fluorescence, below)
   {
      std::vector<const PsfKernelCache*> ks;
      for (size_t gi = 0; gi < m.groups.size() && ks.size() < SplatGpuHost::kMaxKernels; ++gi)
      {
         const Group& g = m.groups[gi];
         if (g.pre || !g.blinkKernel.valid || g.blinkKernel.interpMode == PsfInterpMode::Fft || m.byGroup[gi].empty())
            continue;
         gpuKernelOf[gi] = static_cast<int>(ks.size());
         ks.push_back(&g.blinkKernel);
      }
      SplatGpuHost* h = DefaultBlinkSplatGpu();
      if (h)
      {
         // The camera maps are a function of these (NoiseSetup): kept on the GPU while they stay.
         uint64_t key = 1469598103934665603ull;
         auto mix = [&](double v) {
            unsigned char b[8];
            std::memcpy(b, &v, 8);
            for (unsigned char c : b)
               key = (key ^ c) * 1099511628211ull;
         };
         for (double v : {static_cast<double>(S.seed), static_cast<double>(W), static_cast<double>(H),
                          static_cast<double>(S.sensorH), static_cast<double>(S.rowY0), static_cast<double>(S.window),
                          S.p.offsetAdu, S.p.offsetStdAdu, S.p.gainPhotonsPerAdu, S.p.pixelGainStdFraction,
                          S.p.readNoiseElectrons, S.p.pixelReadNoiseStdFraction})
            mix(v);
         std::string e;
         const auto tg = TimingClock::now();
         if (h->SetKernels(ks, e) &&
             h->SetStatic(W, H, noisePtr->pixelBase, noisePtr->offsetMap.offset, noisePtr->gainMap.gainPhotonsPerAdu,
                          noisePtr->rnMap.readNoiseElectrons, cam, key | 1, e))
            gpuSplat = h;
         TimingLog("gpu.splat-setup", TimingSince(tg), gpuSplat ? nullptr : e.c_str());
      }
      if (!gpuSplat)
         std::fill(gpuKernelOf.begin(), gpuKernelOf.end(), -1);
   }
   std::vector<std::vector<GpuSplatEmitter>> gpuEms(gpuSplat ? slots : 0);
   // A failed GPU batch: its frames' GPU groups splatted here after all (the rest of the movie on the CPU).
   auto cpuSplatGpuGroups = [&](long f0, long k) {
      const long f = f0 + k;
      double dx = 0.0, dy = 0.0;
      if (opt.driftPx)
         opt.driftPx(f, dx, dy);
      else if (drift)
      {
         dx = S.drift[static_cast<size_t>(f)].x / pixelNm;
         dy = S.drift[static_cast<size_t>(f)].y / pixelNm;
      }
      RenderExtras ex = blinkInto;
      ex.parallel = true;
      std::vector<BlinkEvent> ev;
      for (size_t gi = 0; gi < m.groups.size(); ++gi)
      {
         const Group& g = m.groups[gi];
         if (gpuKernelOf[gi] < 0 || (!g.mfFrame.empty() && g.mfFrame[static_cast<size_t>(f)]) || m.BinnedFrame(gi, f))
            continue;
         ev.clear();
         for (uint32_t i : m.buckets[gi][static_cast<size_t>(f)])
            ev.push_back(m.byGroup[gi][i]);
         if (m.varies)
            for (BlinkEvent& e : ev)
               e.excite = m.ExciteAtFrame(f, g.shares, e.xUm, e.yUm, e.zNm);
         RenderPhotonImage(photons[static_cast<size_t>(k)], W, H, ev, f, pixelNm, g.sigmaPx, g.perFrame, 0.0, dx, dy,
                           &g.blinkKernel, zAt(f), nullptr, nullptr, &ex);
      }
   };
   for (long f0 = 0; f0 < N; f0 += batch)
   {
      const long nb = std::min(batch, N - f0);
      // A varying pattern: the batch's states and background maps made here, before the frames render in parallel.
      if (m.varies)
         for (long k = 0; k < nb; ++k)
         {
            m.ExciteFor(m.StateOf(f0 + k));
            m.BgMapFor(f0 + k);
         }
      // The slide under a pattern: the batch's fringes, the least recently used beyond kSlideFringeStates let go (a
      // phase drift is a state per frame, ~3 MB each at 256 px: a long movie held them all; 2026-10-31).
      if (m.slide && S.excite.Patterned() && !S.excite.Mapped())
      {
         SlideMovie& SM = *m.slide;
         std::vector<long> batchStates;
         for (long k = 0; k < nb; ++k)
         {
            const long st = m.StateOf(f0 + k);
            if (std::find(batchStates.begin(), batchStates.end(), st) != batchStates.end())
               continue;
            batchStates.push_back(st);
            SM.fringeOrder.erase(std::remove(SM.fringeOrder.begin(), SM.fringeOrder.end(), st), SM.fringeOrder.end());
            SM.fringeOrder.push_back(st);
            if (!SM.fringes.count(st))
               SM.fringes[st] = m.SlideFringesFor(SM, st);
         }
         while (SM.fringeOrder.size() > std::max<size_t>(kSlideFringeStates, batchStates.size()))
         {
            SM.fringes.erase(SM.fringeOrder.front());
            SM.fringeOrder.erase(SM.fringeOrder.begin());
         }
      }
      tBlinks.Start();
      // The blinks: frame per core, or -- fewer frames than cores (a live
      // frame, a render-ahead batch) -- one frame after the other, each in
      // bands of rows on all cores.
      const bool bands = nb < cores;
      blinkInto.parallel = bands;
      auto blinkFrame = [&](unsigned k) {
         const long f = f0 + static_cast<long>(k);
         frameBlinks[k] = 0;
         frameBinned[k] = 0;
         frameMf[k] = 0;
         if (gpuSplat)
            gpuEms[k].clear();
         if (gt)
         {
            gtEv[k].assign(m.groups.size(), {});
            gtBin[k].assign(m.groups.size(), 0);
         }
         const double bgScale = opt.backgroundScale ? opt.backgroundScale(f) : 1.0;
         if (popsOnly)
            photons[k].assign(n, 0.0f);   // the host splats the background and the SMLM frames' blinks
         else if (!m.bgMap.empty() && !shaped && bgScale == 1.0)
            photons[k] = m.BgMapFor(f);   // the excitation's background map (a varying pattern: the frame's)
         else if (!shaped && bgScale == 1.0)
            photons[k].assign(n, static_cast<float>(m.bg));
         else
         {
            // The adapter's shaped background: x the illumination field, x the fade.
            photons[k].resize(n);
            const std::vector<float>& bgm = m.BgMapFor(f);
            for (size_t i = 0; i < n; ++i)
            {
               double b = bgm.empty() ? m.bg : bgm[i];
               if (shaped)
                  b *= (*opt.illumField)[i];
               photons[k][i] = static_cast<float>(b * bgScale);
            }
         }
         if (gt)
            gtOther[k] = photons[k];   // (the frame before its blinks)
         if (ps)
            phBg[k] = photons[k];
         double dx = 0.0, dy = 0.0;
         if (opt.driftPx)
            opt.driftPx(f, dx, dy);
         else if (drift)
         {
            dx = S.drift[static_cast<size_t>(f)].x / pixelNm;
            dy = S.drift[static_cast<size_t>(f)].y / pixelNm;
         }
         const double zf = zAt(f);
         frameBlinks[k] = 0;
         for (size_t gi = 0; gi < m.groups.size(); ++gi)
         {
            const Group& g = m.groups[gi];
            if (g.pre)
               continue;
            if (!g.mfFrame.empty() && g.mfFrame[static_cast<size_t>(f)])
            {
               frameMf[k] = 1;   // the blink population draws it
               continue;
            }
            const bool binnedFrame = m.BinnedFrame(gi, f);
            if (popsOnly && !binnedFrame)
               continue;   // the host splats them (FluorescenceSimpleGroup::splatFrame)
            fe[k].clear();
            for (uint32_t i : m.buckets[gi][static_cast<size_t>(f)])
               fe[k].push_back(m.byGroup[gi][i]);
            if (m.varies)
               for (BlinkEvent& e : fe[k])
                  e.excite = m.ExciteAtFrame(f, g.shares, e.xUm, e.yUm, e.zNm);
            frameBlinks[k] += static_cast<long>(fe[k].size());
            if (gt)
            {
               gtEv[k][gi] = fe[k];
               gtBin[k][gi] = binnedFrame ? 1 : 0;
            }
            if (binnedFrame)
            {
               frameBinned[k] = 1;
               if (noPixels)
                  continue;   // (the ground truth takes the events, not the frame)
               std::vector<FrameEmitter> ems;
               CollectFrameEmitters(fe[k], f, W, H, pixelNm, g.perFrame, dx, dy,
                                    g.blinkKernel.valid ? &g.blinkKernel : nullptr, zf, blinkInto.illumField, ems);
               g.binned.Render(ems, photons[k], nullptr);
               continue;
            }
            if (noPixels)
               continue;
            if (gpuKernelOf[gi] >= 0)
               CollectGpuEmitters(fe[k], f, W, H, pixelNm, g.perFrame, dx, dy, g.blinkKernel, zf, &blinkInto, gpuEms[k],
                                  nullptr, nullptr, gpuKernelOf[gi], m.S.blinkMinPhotons);
            else
               RenderPhotonImage(photons[k], W, H, fe[k], f, pixelNm, g.sigmaPx, g.perFrame, 0.0, dx, dy,
                                 g.blinkKernel.valid ? &g.blinkKernel : nullptr, zf, nullptr, nullptr, &blinkInto);
         }
      };
      if (bands)
         for (long k = 0; k < nb; ++k)
            blinkFrame(static_cast<unsigned>(k));
      else
         ParallelFor(static_cast<unsigned>(nb), blinkFrame);
      tBlinks.Stop();
      // The continuous populations, frame by frame.
      std::vector<std::vector<std::string>> paths(static_cast<size_t>(nb));
      tPops.Start();
      for (long k = 0; k < nb; ++k)
      {
         const long f = f0 + k;
         const double zf = zAt(f);
         // The continuous light goes into the frame and, with the ground truth, its blink-free copy alike (the same
         // float terms in the same order); a run that drops the frames, into the copy alone.
         std::vector<float>& img = gt && noPixels ? gtOther[static_cast<size_t>(k)] : photons[static_cast<size_t>(k)];
         std::vector<float>* img2 = gt && !noPixels ? &gtOther[static_cast<size_t>(k)] : nullptr;
         for (Population& p : m.pops)
         {
            if (m.gtNoImages && noPixels)
               break;   // (nothing reads it: Begin)
            const Group& g = m.groups[p.group];
            // The unweighted image (a drifting sample: its images at the frame's drift), or nullptr.
            std::vector<float> driftImage;
            auto unweighted = [&]() -> const std::vector<float>* {
               if (p.mf.empty())
                  return nullptr;
               const size_t nj = m.NodeOf(p, f);
               if (!drift)
                  return &m.ImageAt(p, nj, zf);
               driftImage.assign(n, 0.0f);
               m.DriftMeanField(p, nj, f, zBaseAt(f), S.drift[static_cast<size_t>(f)], driftImage);
               return &driftImage;
            };
            if (p.state == ISC_STATE_BLINK)
            {
               if (!g.mfFrame[static_cast<size_t>(f)])
                  continue;   // drawn from its events (splat or binned)
               if (p.weighted)
                  m.BlinkWeightedFrame(p, f, zf, img, img2);
               else if (const std::vector<float>* image = unweighted())
               {
                  const float mp = static_cast<float>(m.FramePhotons(p, f));
                  for (size_t i = 0; i < n; ++i)
                     img[i] += static_cast<float>(static_cast<double>(mp) * (*image)[i]);
                  if (img2)
                     for (size_t i = 0; i < n; ++i)
                        (*img2)[i] += static_cast<float>(static_cast<double>(mp) * (*image)[i]);
               }
               if (ps && ps->Wants(PhotonDye))
               {
                  // (the photon arrivals: a mean-field frame has no blinks to draw them from, so its light per pixel)
                  phTerm.assign(n, 0.0f);
                  if (p.weighted)
                     m.BlinkWeightedFrame(p, f, zf, phTerm, nullptr);
                  else if (const std::vector<float>* image = unweighted())
                  {
                     const float mp = static_cast<float>(m.FramePhotons(p, f));
                     for (size_t i = 0; i < n; ++i)
                        phTerm[i] = static_cast<float>(static_cast<double>(mp) * (*image)[i]);
                  }
                  phPixels(f, phTerm.data(), 0, 16u + static_cast<uint32_t>(p.group), PhotonDye, &g.colour);
               }
               p.meanFieldFrames++;
               paths[static_cast<size_t>(k)].push_back("blinks: mean-field (FFT)");
               continue;
            }
            if (m.IsMeanField(p, f))
            {
               if (!p.mfBuilt)
               {
                  // A population that turns mean-field later: never (they only
                  // decay), but keep the frame valid.
                  continue;
               }
               // (A weighted population with rates: each tile at its light, RateWeightedFrame; under drift in the
               // drift's weights.)
               if (p.weighted && p.rates && !drift)
                  m.RateWeightedFrame(p, f, zf, img, img2);
               else if (const std::vector<float>* image = unweighted())
               {
                  if (p.weighted)
                  {
                     // Frame 0 at each entry's clock, every one f exposures later (its decay the same everywhere;
                     // with rates already in the image's weights).
                     const double sc = !p.rates && p.decay > 0 ? std::exp(-p.decay * f * S.expSec) : 1.0;
                     for (size_t i = 0; i < n; ++i)
                        img[i] += static_cast<float>(sc * (*image)[i]);
                     if (img2)
                        for (size_t i = 0; i < n; ++i)
                           (*img2)[i] += static_cast<float>(sc * (*image)[i]);
                  }
                  else
                  {
                     const float mp = static_cast<float>(m.FramePhotons(p, f));
                     for (size_t i = 0; i < n; ++i)
                        img[i] += static_cast<float>(static_cast<double>(mp) * (*image)[i]);
                     if (img2)
                        for (size_t i = 0; i < n; ++i)
                           (*img2)[i] += static_cast<float>(static_cast<double>(mp) * (*image)[i]);
                  }
               }
               p.meanFieldFrames++;
               paths[static_cast<size_t>(k)].push_back(std::string(PopulationName(p.state)) + ": mean-field (FFT)");
            }
            else
            {
               double ddx = 0.0, ddy = 0.0;
               if (opt.driftPx)
                  opt.driftPx(f, ddx, ddy);
               else if (drift)
               {
                  ddx = S.drift[static_cast<size_t>(f)].x / pixelNm;
                  ddy = S.drift[static_cast<size_t>(f)].y / pixelNm;
               }
               if (m.varies && !p.meanLight)
               {
                  // The pattern of this frame at every dye: the running image made afresh.
                  for (BlinkEvent& e : p.wins)
                     e.excite = m.ExciteAtFrame(f, g.shares, e.xUm, e.yUm, e.zNm);
                  p.accFrame = -1;
               }
               m.AdvanceAcc(p, f, zf, ddx, ddy);
               const double perFrame = p.rate * S.expSec;
               for (size_t i = 0; i < n; ++i)
                  if (p.acc[i] != 0)
                     img[i] += static_cast<float>(perFrame * p.acc[i]);
               if (img2)
                  for (size_t i = 0; i < n; ++i)
                     if (p.acc[i] != 0)
                        (*img2)[i] += static_cast<float>(perFrame * p.acc[i]);
               // Windows that start or end inside this frame: their overlap.
               std::vector<BlinkEvent> partial;
               for (const BlinkEvent& e : p.wins)
                  if (e.tStart < f + 1 && e.tEnd > f && !(e.tStart <= f && e.tEnd >= f + 1))
                     partial.push_back(e);
               RenderPhotonImage(img, W, H, partial, f, pixelNm, g.sigmaPx, perFrame, 0.0, ddx, ddy,
                                 g.kernel.valid ? &g.kernel : nullptr, zf, nullptr, nullptr, &into);
               if (img2)
                  RenderPhotonImage(*img2, W, H, partial, f, pixelNm, g.sigmaPx, perFrame, 0.0, ddx, ddy,
                                    g.kernel.valid ? &g.kernel : nullptr, zf, nullptr, nullptr, &into);
               p.perDyeFrames++;
               paths[static_cast<size_t>(k)].push_back(std::string(PopulationName(p.state)) + ": per dye (" +
                                                       std::to_string(p.wins.size()) + " windows)");
            }
         }
         // The fiducial beads, last (a host splatting the blinks itself still gets them in this image).
         if (m.fid && !m.fid->comps.empty())
         {
            const auto tb = TimingClock::now();
            double ddx = 0.0, ddy = 0.0;
            if (opt.driftPx)
               opt.driftPx(f, ddx, ddy);
            else if (drift)
            {
               ddx = S.drift[static_cast<size_t>(f)].x / pixelNm;
               ddy = S.drift[static_cast<size_t>(f)].y / pixelNm;
            }
            // (into the frame only: the ground truth's copy has no beads)
            RenderFiducials(photons[static_cast<size_t>(k)], W, H, *m.fid, f, zf, pixelNm, !drift && !opt.driftPx, ddx,
                            ddy);
            if (ps && ps->Wants(PhotonBead))
            {
               phTerm.assign(n, 0.0f);
               RenderFiducials(phTerm, W, H, *m.fid, f, zf, pixelNm, !drift && !opt.driftPx, ddx, ddy);
               phPixels(f, phTerm.data(), 0, 3, PhotonBead, &m.phBeadColour);
            }
            const double sec = TimingSince(tb);
            m.fid->sec += sec;
            tFid += sec;
            std::string path = "fiducials: ";
            for (size_t c = 0; c < m.fid->comps.size(); ++c)
               path += (c ? ", " : "") + std::to_string(m.fid->comps[c].beads.size()) + " " + m.fid->comps[c].c.id;
            paths[static_cast<size_t>(k)].push_back(path);
         }
         // The fluorescent slide (no drift: the layer is the same everywhere; its bleached pattern stays put).
         if (m.slide)
         {
            const auto ts = TimingClock::now();
            {
               const SlideFringes* fr = nullptr;
               if (!m.slide->fringes.empty())
               {
                  auto it = m.slide->fringes.find(m.StateOf(f));
                  fr = it != m.slide->fringes.end() ? it->second.get() : nullptr;
               }
               RenderSlide(img, *m.slide, f, fr);
               if (img2)
                  RenderSlide(*img2, *m.slide, f, fr);
               if (ps && ps->Wants(PhotonBackground))
               {
                  phTerm.assign(n, 0.0f);
                  RenderSlide(phTerm, *m.slide, f, fr);
                  phPixels(f, phTerm.data(), 0, 2, PhotonBackground, &m.phSlideColour);
               }
            }
            m.slide->sec += TimingSince(ts);
            paths[static_cast<size_t>(k)].push_back("slide: " + std::to_string(m.slide->comps.size()) + " dyes, " +
                                                    std::to_string(m.slide->geos.empty() ? 0 : m.slide->geos[0].nodes) +
                                                    " heights");
         }
         // The test specimen's chrome (the same every frame; no drift: a limit).
         if (m.tt)
         {
            const auto ts = TimingClock::now();
            size_t sj = 0;   // the frame's pattern state's image
            if (m.tt->states.size() > 1)
            {
               const long st = m.StateOf(f);
               for (size_t j = 0; j < m.tt->states.size(); ++j)
                  if (m.tt->states[j] == st)
                     sj = j;
            }
            auto add = [&](std::vector<float>& to) {
               for (const TtMovie::Comp& C : m.tt->comps)
               {
                  const std::vector<float>& im = C.imgs[std::min(sj, C.imgs.size() - 1)];
                  for (size_t i = 0; i < n && i < im.size(); ++i)
                     to[i] += im[i];
               }
            };
            add(img);
            if (img2)
               add(*img2);
            if (ps && ps->Wants(PhotonBackground))
            {
               phTerm.assign(n, 0.0f);
               add(phTerm);
               phPixels(f, phTerm.data(), 0, 5, PhotonBackground, nullptr);
            }
            m.tt->sec += TimingSince(ts);
            paths[static_cast<size_t>(k)].push_back("test specimen: " + std::to_string(m.tt->comps.size()) +
                                                    " components, " + std::to_string(m.tt->dyes) + " equivalent dyes");
         }
         // The CSLM pinhole: every fluorescence through the frame's sweep map on the camera (what of the scan passed
         // each pixel's pinhole image this frame), before the lamp and the noise.
         if (m.pinhole && !(m.gtNoImages && noPixels))
         {
            const auto tp = TimingClock::now();
            const std::shared_ptr<const std::vector<float>> cf = m.PinSweep(f);
            if (cf && cf->size() == n)
            {
               if (!noPixels)
                  for (size_t i = 0; i < n; ++i)
                     photons[static_cast<size_t>(k)][i] *= (*cf)[i];
               if (gt)
                  for (size_t i = 0; i < n; ++i)
                     gtOther[static_cast<size_t>(k)][i] *= (*cf)[i];
            }
            TimingLog("fl.pinhole-sweep", TimingSince(tp));
         }
         if (gt)
         {
            const auto tg = TimingClock::now();
            double gdx = 0.0, gdy = 0.0;
            if (opt.driftPx)
               opt.driftPx(f, gdx, gdy);
            else if (drift)
            {
               gdx = S.drift[static_cast<size_t>(f)].x / pixelNm;
               gdy = S.drift[static_cast<size_t>(f)].y / pixelNm;
            }
            GroundTruth::Frame fr;
            fr.frame = gtBase + f;
            fr.tSec = S.t0Sec + f * S.expSec;
            fr.expSec = S.expSec;
            fr.stageXUm = ScopeSpecGet(m.spec, "x");
            fr.stageYUm = ScopeSpecGet(m.spec, "y");
            fr.focusUm = zBaseAt(f);
            fr.focusWorldUm = S.q.zRefUm + zf;
            if (drift)
            {
               fr.driftXNm = S.drift[static_cast<size_t>(f)].x;
               fr.driftYNm = S.drift[static_cast<size_t>(f)].y;
               fr.driftZNm = S.drift[static_cast<size_t>(f)].z;
            }
            if (S.excite.Patterned())
            {
               fr.patternAngle = static_cast<int>(info.patternStates[3 * static_cast<size_t>(f)]);
               fr.patternPhase = static_cast<int>(info.patternStates[3 * static_cast<size_t>(f) + 1]);
            }
            if (gt->window.frames)   // (a movie in strips: the first strip's)
               gt->frames.push_back(fr);
            gt->frameBase = gtBase + f + 1;   // (the next movie's frames follow this one's)
            // The frame's non-blink light: the frame before its blinks, with its continuous light and no beads.
            const std::vector<float>& gtBg = gtOther[static_cast<size_t>(k)];
            const double gtCoreHalf = GroundTruth::kCoreBoxNm / 2 / pixelNm;   // the core's half side, camera px
            const RenderExtras& gi = blinkInto;
            const bool beads = m.fid && !m.fid->comps.empty();
            // A CSLM pinhole: a blink's light on the camera x the frame's sweep map at it.
            const std::shared_ptr<const std::vector<float>> gtCf = m.pinhole ? m.PinSweep(f) : nullptr;
            auto cfAt = [&](double xPx, double yPx) {
               if (!gtCf || gtCf->size() != n)
                  return 1.0;
               const long xi = std::lround(xPx), yi = std::lround(yPx);
               if (xi < 0 || yi < 0 || xi >= static_cast<long>(W) || yi >= static_cast<long>(H))
                  return 0.0;
               return static_cast<double>((*gtCf)[static_cast<size_t>(yi) * W + static_cast<size_t>(xi)]);
            };
            // The blinks drawn, with their photons on the camera and the light under their PSF.
            for (size_t gj = 0; gj < m.groups.size(); ++gj)
            {
               const std::vector<BlinkEvent>& ev = gtEv[static_cast<size_t>(k)][gj];
               const Group& g = m.groups[gj];
               const bool binned = gtBin[static_cast<size_t>(k)][gj] != 0;
               const PsfKernelCache* kern = g.blinkKernel.valid ? &g.blinkKernel : nullptr;
               const double epd = gt->labels[static_cast<size_t>(gtLabel[gj])].emittedPerDetected;
               // The events in chunks on threads, each with a scratch image of its own; the rows kept in event order.
               const unsigned chunks = static_cast<unsigned>(std::min<size_t>(ev.size(), 16));
               if (gtScratch.size() < chunks)
                  gtScratch.resize(chunks);
               std::vector<GroundTruth::Emitter> rows(ev.size());
               std::vector<char> keep(ev.size(), 0);
               ParallelFor(chunks, [&](unsigned c) {
                  const size_t a = ev.size() * c / chunks, b = ev.size() * (c + 1) / chunks;
               std::vector<BlinkEvent> single(1);
               std::vector<FrameEmitter> one;
               for (size_t ei = a; ei < b; ++ei)
               {
                  const BlinkEvent& e = ev[ei];
                  single[0] = e;
                  one.clear();
                  CollectFrameEmitters(single, f, W, H, pixelNm, g.perFrame, gdx, gdy, kern, zf, gi.illumField, one);
                  if (one.empty())
                     continue;
                  const FrameEmitter& em = one[0];
                  if (!gt->window.Owns(em.yPx))
                     continue;   // (a movie in strips: another strip's)
                  if (!binned && (em.photons < m.S.blinkMinPhotons || em.photons <= 0))
                     continue;   // not drawn (blink-min-photons)
                  if (em.photons < gt->minCorePhotons)
                     continue;   // (in its core it is fewer still)
                  // its core first: a blink short of the threshold there needs no footprint (the row is not kept)
                  const double core = FootprintCore(W, H, kern, em.zIndex, g.sigmaPx, em.xPx, em.yPx, gtCoreHalf);
                  const double cfe = cfAt(em.xPx, em.yPx);
                  if (!(em.photons * core * cfe >= gt->minCorePhotons))
                     continue;
                  const EmitterFootprint fp = FootprintWithCore(gtScratch[c], W, H, kern, em.zIndex, g.sigmaPx, em.xPx,
                                                                em.yPx, gtBg, core);
                  GroundTruth::Emitter& r = rows[ei];
                  r.frame = gtBase + f;
                  r.kind = GroundTruth::Emitter_;
                  r.regime = binned ? GroundTruth::Binned : GroundTruth::Splat;
                  r.label = gtLabel[gj];
                  r.id = e.id;
                  r.structure = e.structure;
                  r.state = e.state;
                  r.xUm = e.xUm + S.q.originXUm;
                  r.yUm = e.yUm + S.q.originYUm;
                  r.zUm = e.zNm / 1000.0 + S.q.zRefUm;
                  r.xPx = em.xPx;
                  r.yPx = em.yPx + gt->window.rowY0;
                  r.zFocusNm = e.zNm - zf * 1000.0;
                  r.onFraction = em.overlap;
                  r.detected = em.photons;
                  r.onCamera = em.photons * fp.onCamera * cfe;
                  r.emitted = em.photons * epd;
                  r.bg = fp.bg;
                  r.bgCentre = fp.bgCentre;
                  r.core = em.photons * fp.core * cfe;
                  r.excite = e.excite;
                  keep[ei] = r.core >= gt->minCorePhotons;
               }
               });
               for (size_t ei = 0; ei < ev.size(); ++ei)
                  if (keep[ei])
                     gt->emitters.push_back(rows[ei]);
            }
            // The beads: each one's photons, its footprint (made again when the focus or the drift moves).
            for (size_t c = 0; beads && c < m.fid->comps.size(); ++c)
            {
               const FiducialMovieComponent& F = m.fid->comps[c];
               // the beads on threads (each its own row and footprint; the bead splat is safe to share), kept in order
               std::vector<GroundTruth::Emitter> rows(F.beads.size());
               std::vector<char> keep(F.beads.size(), 0);
               std::vector<double> phs(F.beads.size());   // (serially: the frame's light, as RenderFiducials asks it)
               for (size_t b = 0; b < F.beads.size(); ++b)
                  phs[b] = FiducialBeadPhotons(*m.fid, F, F.beads[b], f);
               const unsigned chunks = static_cast<unsigned>(std::min<size_t>(F.beads.size(), 16));
               ParallelFor(chunks, [&](unsigned ch) {
               std::vector<float> alone;
               for (size_t b = F.beads.size() * ch / chunks; b < F.beads.size() * (ch + 1) / chunks; ++b)
               {
                  const FiducialBeadSite& e = F.beads[b];
                  const double ph = phs[b];
                  if (!(ph >= gt->minCorePhotons))
                     continue;
                  if (!gt->window.Owns(e.yUm * 1000.0 / pixelNm + gdy))
                     continue;   // (a movie in strips: another strip's)
                  GtBeadFp& bf = gtBeadFp[c][b];
                  const double xPx = e.xUm * 1000.0 / pixelNm + gdx, yPx = e.yUm * 1000.0 / pixelNm + gdy;
                  if (!(bf.zf == zf && bf.dx == gdx && bf.dy == gdy))
                  {
                     alone.assign(n, 0.0f);
                     SplatFiducialBead(alone, W, H, F, e, zf, pixelNm, 1.0, gdx, gdy);
                     bf.fp = SparseFootprintOf(alone, W, H, xPx, yPx);
                     bf.fp.core = FiducialBeadCore(F, e, zf, pixelNm, gdx, gdy, W, H, gtCoreHalf);
                     bf.zf = zf;
                     bf.dx = gdx;
                     bf.dy = gdy;
                  }
                  const EmitterFootprint fp = ApplyFootprint(bf.fp, gtBg);
                  GroundTruth::Emitter& r = rows[b];
                  r.frame = gtBase + f;
                  r.kind = GroundTruth::Fiducial;
                  r.regime = GroundTruth::Bead;
                  r.xUm = e.xUm + S.q.originXUm;
                  r.yUm = e.yUm + S.q.originYUm;
                  r.zUm = e.zNm / 1000.0 + S.q.zRefUm;
                  r.xPx = xPx;
                  r.yPx = yPx + gt->window.rowY0;
                  r.zFocusNm = e.zNm - zf * 1000.0;
                  r.detected = ph;
                  r.onCamera = ph * fp.onCamera;
                  r.bg = fp.bg;
                  r.bgCentre = fp.bgCentre;
                  r.core = ph * fp.core;
                  r.beadNm = e.d;
                  keep[b] = r.core >= gt->minCorePhotons;
               }
               });
               for (size_t b = 0; b < F.beads.size(); ++b)
                  if (keep[b])
                     gt->emitters.push_back(rows[b]);
            }
            TimingLog("fl.ground-truth", TimingSince(tg));
            // The photon arrivals (PhotonArrivals.h): every blink of the frame (no blink-min-photons, halo or core
            // cut) as its dye's train over the part of the frame it is ON, each photon's landing point drawn from its
            // PSF plane; then the background and the dark counts per pixel.
            if (ps && ps->Wants(PhotonDye))
            {
               const auto tp = TimingClock::now();
               for (size_t gj = 0; gj < m.groups.size(); ++gj)
               {
                  const std::vector<BlinkEvent>& ev = gtEv[static_cast<size_t>(k)][gj];
                  const Group& g = m.groups[gj];
                  if (ev.empty() || !(g.excitationPerSec > 0))
                     continue;
                  const PsfKernelCache* kern = g.kernel.valid ? &g.kernel : nullptr;
                  const double pd0 = g.detectedPerSec / g.excitationPerSec;
                  const unsigned chunks = static_cast<unsigned>(std::min<size_t>(ev.size(), 16));
                  std::vector<std::vector<Photon>> parts(chunks);
                  std::vector<double> exps(chunks, 0.0), sats(chunks, 0.0);
                  ParallelFor(chunks, [&](unsigned c) {
                     std::vector<BlinkEvent> single(1);
                     std::vector<FrameEmitter> one;
                     std::vector<double> times;
                     for (size_t ei = ev.size() * c / chunks; ei < ev.size() * (c + 1) / chunks; ++ei)
                     {
                        const BlinkEvent& e = ev[ei];
                        single[0] = e;
                        one.clear();
                        CollectFrameEmitters(single, f, W, H, pixelNm, g.perFrame, gdx, gdy, kern, zf, gi.illumField, one);
                        if (one.empty())
                           continue;
                        const FrameEmitter& em = one[0];
                        if (!gt->window.Owns(em.yPx) || !(em.photons > 0) || !(em.overlap > 0))
                           continue;
                        // Its light (the excitation's factor: the rate of its cycles) and its brightness (the
                        // blink's own factor: the chance a cycle is detected).
                        const double bright = e.brightness > 0 ? e.brightness : 1.0;
                        const double light = em.photons / (g.perFrame * em.overlap * bright);
                        // (to single precision: the excitation factor comes through the system's exp, whose last bit
                        // differs between platforms; the list must not)
                        const double kx = PhotonRound(g.excitationPerSec * light), pd = PhotonRound(pd0 * bright);
                        const double a = std::max(static_cast<double>(f), e.tStart), b = std::min(f + 1.0, e.tEnd);
                        const double s0 = S.t0Sec + a * S.expSec, s1 = S.t0Sec + b * S.expSec;
                        PhotonRng u(phSeed, static_cast<uint32_t>(gtBase + f),
                                    PhotonEmitterKey(e.id, e.structure, e.state) ^
                                       static_cast<uint32_t>(std::llround((S.t0Sec + e.tStart * S.expSec) * 1e6)));
                        times.clear();
                        EmitterTrain(u, s0, s1, kx, pd, g.lifetimeSec, ps->opt.antibunch, times);
                        exps[c] += em.photons;
                        sats[c] += em.photons - EmitterRate(kx, pd, g.lifetimeSec, ps->opt.antibunch) * (s1 - s0);
                        std::shared_ptr<const PsfSampler::Table> table = kern ? ps->sampler.For(*kern, em.zIndex) : nullptr;
                        if (kern && !table)
                           continue;
                        for (double t : times)
                        {
                           double ox = 0, oy = 0;
                           if (table)
                              table->Draw(u, ox, oy);
                           else
                              PsfSampler::Gaussian(g.sigmaPx, u, ox, oy);
                           const uint16_t nm = g.colour.Draw(u.Uniform());
                           ps->Add(parts[c], t, em.xPx + ox, em.yPx + oy, gt->window.rowY0, PhotonDye, e.id, nm);
                        }
                     }
                  });
                  double ex = 0, sat = 0;
                  for (unsigned c = 0; c < chunks; ++c)
                  {
                     ex += exps[c];
                     sat += sats[c];
                     if (c)
                        parts[0].insert(parts[0].end(), parts[c].begin(), parts[c].end());
                  }
                  ps->saturated += sat;
                  if (ps->Expect(PhotonDye, ex))
                     ps->Take(gtBase + f, std::move(parts[0]));
               }
               TimingLog("fl.photons-blinks", TimingSince(tp));
            }
            if (ps)
            {
               const auto tp = TimingClock::now();
               phPixels(f, phBg[static_cast<size_t>(k)].data(), 0, 1, PhotonBackground, &m.phBgColour);
               phPixels(f, nullptr, cam.darkCurrentElectrons, 4, PhotonDark, nullptr);
               ps->NoteSpan(S.t0Sec + f * S.expSec, S.t0Sec + (f + 1) * S.expSec);
               if (gt->window.frames)
                  ps->framesSeen = gtBase + f + 1;
               TimingLog("fl.photons-pixels", TimingSince(tp));
            }
         }
      }
      tPops.Stop();
      tNoise.Start();
      bool batchAdu = false;   // (hostAdu: this batch's frames are ADU, made on the GPU)
      if (noPixels)
         for (long k = 0; k < nb; ++k)
         {
            if (adu[static_cast<size_t>(k)].size() != n)
               adu[static_cast<size_t>(k)].assign(n, 0);
         }
      else if (gpuSplat && (!opt.onPhotons || hostAdu) &&
               std::any_of(gpuEms.begin(), gpuEms.begin() + std::min<long>(nb, static_cast<long>(gpuEms.size())),
                           [](const std::vector<GpuSplatEmitter>& e) { return !e.empty(); }))
      {
         // (A batch without blinks on the GPU takes the CPU's noise below: the round trip of its images cost more than
         // the noise, 2026-11-24: WideField 1024 px 200 frames 0.99 s on an A40 against ~0.2 s on 32 cores.)
         // The batch's blinks and noise on the GPU; a failure: those frames' blinks here, the rest on the CPU.
         std::vector<std::vector<GpuSplatEmitter>> part;
         if (static_cast<size_t>(nb) < gpuEms.size())
            part.assign(gpuEms.begin(), gpuEms.begin() + nb);
         std::vector<uint32_t> ids(static_cast<size_t>(nb));
         std::vector<const std::vector<float>*> xs(static_cast<size_t>(nb));
         std::vector<std::vector<uint16_t>*> os(static_cast<size_t>(nb));
         for (long k = 0; k < nb; ++k)
         {
            ids[static_cast<size_t>(k)] = (hostAdu ? opt.hostNoise.frame0 : 0u) + static_cast<uint32_t>(f0 + k);
            xs[static_cast<size_t>(k)] = &photons[static_cast<size_t>(k)];
            os[static_cast<size_t>(k)] = &adu[static_cast<size_t>(k)];
         }
         std::string e;
         const auto tg = TimingClock::now();
         const bool ok = gpuSplat->RenderFrames(part.empty() ? gpuEms : part, ids, xs, cam,
                                                hostAdu ? opt.hostNoise.seed : noisePtr->noiseSeed, os, e);
         TimingLog("gpu.splat-frames", TimingSince(tg), ok ? nullptr : e.c_str());
         batchAdu = ok && hostAdu;
         if (!ok)
         {
            for (long k = 0; k < nb; ++k)
               cpuSplatGpuGroups(f0, k);
            gpuSplat = nullptr;
            std::fill(gpuKernelOf.begin(), gpuKernelOf.end(), -1);
            // (a host with its own noise: the photons go to it, below)
            if (!opt.onPhotons)
            ParallelFor(static_cast<unsigned>(nb), [&](unsigned k) {
               ApplyNoiseChain(photons[k], adu[k], W, H, cam, noisePtr->offsetMap, noisePtr->gainMap, noisePtr->rnMap,
                               noisePtr->noiseSeed, static_cast<uint32_t>(f0 + static_cast<long>(k)), false,
                               noisePtr->pixelBase);
            });
         }
      }
      else if (!opt.onPhotons && nb == 1)
         // (One frame, a live frame or a snap: its noise in row bands on all cores; the draws are per pixel, the same.)
         ApplyNoiseChain(photons[0], adu[0], W, H, cam, noisePtr->offsetMap, noisePtr->gainMap, noisePtr->rnMap,
                         noisePtr->noiseSeed, static_cast<uint32_t>(f0), true, noisePtr->pixelBase);
      else if (!opt.onPhotons)
         ParallelFor(static_cast<unsigned>(nb), [&](unsigned k) {
            ApplyNoiseChain(photons[k], adu[k], W, H, cam, noisePtr->offsetMap, noisePtr->gainMap, noisePtr->rnMap,
                            noisePtr->noiseSeed, static_cast<uint32_t>(f0 + static_cast<long>(k)), false, noisePtr->pixelBase);
         });
      tNoise.Stop();
      tWrite.Start();
      bool more = true;
      for (long k = 0; k < nb && more; k++)
      {
         blinks += frameBlinks[static_cast<size_t>(k)];
         binnedFrames += frameBinned[static_cast<size_t>(k)];
         more = batchAdu ? opt.hostNoise.onAdu(f0 + k, adu[static_cast<size_t>(k)])
                : opt.onPhotons ? opt.onPhotons(f0 + k, photons[static_cast<size_t>(k)])
                                : onFrame(f0 + k, adu[static_cast<size_t>(k)]);
         if (progress && *progress)
         {
            // Which backend drew this frame: the SMLM splat for blinks, mean-field or per dye per population.
            std::string j = "{\"frame\":" + std::to_string(f0 + k) + ",\"frames\":" + std::to_string(N) +
                            ",\"blinks\":" + std::to_string(frameBlinks[static_cast<size_t>(k)]) + ",\"backends\":[";
            bool first = true;
            if (m.anyBlinks && !(frameMf[static_cast<size_t>(k)] && !frameBlinks[static_cast<size_t>(k)]))
            {
               j += "\"SMLM: " + std::to_string(frameBlinks[static_cast<size_t>(k)]) +
                    (frameBinned[static_cast<size_t>(k)] ? " blinks (binned FFT)\""
                                                     : gpuSplat ? " blinks (splat, GPU)\"" : " blinks (splat)\"");
               first = false;
            }
            for (const std::string& s : paths[static_cast<size_t>(k)])
            {
               j += (first ? "\"" : ",\"") + JsonEscape(s) + "\"";
               first = false;
            }
            j += "]}";
            (*progress)("frames", static_cast<double>(f0 + k + 1) / N, j);
         }
      }
      tWrite.Stop();
      if (!more)
         break;
   }
   // The ground truth's movie end: the dyes seen again merged, the new rows' sites and dipoles (core queries over
   // chunks of them along x).
   if (gt)
   {
      const auto td = TimingClock::now();
      const size_t asked = gt->EndMovie(gtEmFrom, [&](const double box[6], const std::vector<double>& ids, std::vector<double>& rows) {
         return m.cache.source.DyeDetails(box[0], box[1], box[2], box[3], box[4], box[5], ids, rows);
      }, ISC_DYE_DETAIL_STRIDE);
      TimingLog("fl.ground-truth-details", TimingSince(td), std::to_string(asked).c_str());
   }
   info.totalSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - m.t0).count();
   tBlinks.Log("fl.frame.blinks (batches)");
   tPops.Log("fl.frame.continuous");
   tNoise.Log("fl.frame.noise (batches)");
   tWrite.Log("fl.frame.onFrame");
   if (m.driftSecWeights + m.driftSecImages + m.driftSecCoef + m.driftSecShift > 0)
   {
      TimingLog("fl.drift.weights", m.driftSecWeights);
      TimingLog("fl.drift.images", m.driftSecImages);
      TimingLog("fl.drift.coefficients", m.driftSecCoef);
      TimingLog("fl.drift.shift", m.driftSecShift);
      m.driftSecWeights = m.driftSecImages = m.driftSecCoef = m.driftSecShift = 0;
   }
   if (m.fid)
      TimingLog("fl.fiducials", tFid, (std::to_string(m.fid->sites) + " beads").c_str());
   if (m.slide)
      TimingLog("fl.slide", m.slide->sec);
   if (m.tt)
      TimingLog("fl.tt", m.tt->sec);
   if (TimingEnabled())
   {
      char b[160];
      std::snprintf(b, sizeof b, "blinks %ld, binned frames %ld, groups %zu, populations %zu, ParallelFor spawns %lu",
                    blinks, binnedFrames, m.groups.size(), m.pops.size(), ParallelForSpawns().load() - spawns0);
      TimingLog("fl.total", info.totalSec, b);
   }
   return true;
}

bool ScopeBrightfieldSpec(const ScopeSpec& spec, BrightfieldSpec& bs, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   ScopeSetup S;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   bs = BrightfieldSpec();
   bs.originXUm = S.q.originXUm;
   bs.originYUm = S.q.originYUm;
   bs.width = S.W;
   bs.height = S.H;
   bs.pixelUm = S.p.pixelSizeNm / 1000.0;
   bs.quality = static_cast<int>(std::min(4.0, std::max(1.0, O("bf-quality"))));
   bs.sources = static_cast<int>(std::min(1024.0, std::max(0.0, O("bf-sources"))));
   bs.upscale = static_cast<int>(std::min(8.0, std::max(0.0, O("bf-upscale"))));
   bs.sub = static_cast<int>(std::min(16.0, std::max(0.0, O("bf-sub"))));
   bs.sliceUm = O("bf-slice-um") < 0 ? -1.0 : std::max(0.0, O("bf-slice-um"));
   bs.marginUm = std::max(0.0, O("bf-margin-um"));
   // A drifting sample: the frames are the grid's image shifted, so the
   // margin grows by the xy drift (plus a pixel).
   if (S.driftOn)
      bs.marginUm = bs.Resolved().marginUm + (std::ceil(S.driftRange.MaxXyNm() / S.p.pixelSizeNm) + 1.0) *
                                                 S.p.pixelSizeNm / 1000.0;
   bs.condenserNa = std::max(0.0, O("bf-condenser-na"));
   bs.wavelengthNm = std::max(1.0, O("bf-wavelength-nm"));
   bs.na = std::max(0.01, O("na"));
   bs.nMedium = O("bf-n-medium");
   bs.nCytoplasm = O("bf-n-cytoplasm");
   bs.nNucleus = O("bf-n-nucleus");
   bs.nMicrotubule = O("bf-n-microtubule");
   bs.absorptionPerUm = std::max(0.0, O("bf-absorption-per-um"));
   bs.zernike = ZeroZernikeCoefficients();
   if (O("bf-aberrations") != 0)
   {
      PsfGeneratorRequest req;
      std::string e;
      if (ScopePsfRequest(spec, bs.wavelengthNm, req, e))
      {
         bool ok = false;
         bs.zernike = ParseZernikeCoefficients(req.zernikeCoefficients, ok);
      }
      else if (!e.empty())
      {
         err = e;
         return false;
      }
   }
   return true;
}

// The ground truth's row of a frame no fluorescence movie draws (the lamp alone, no light; GroundTruth.h): its time,
// stage, focus and drift as FluorescenceMovie::Render writes a frame's, numbered on from the frames before (a
// recording's later fluorescence frames keep their index in the movie). No sink: nothing.
static void GroundTruthPlainFrame(const ScopeSetup& S, const ScopeSpec& spec, long f)
{
   GroundTruth* const gt = ActiveGroundTruth();
   if (!gt)
      return;
   gt->width = S.W;
   gt->height = S.H;
   gt->pixelNm = S.p.pixelSizeNm;
   GroundTruth::Frame fr;
   fr.frame = gt->frameBase;
   fr.tSec = S.t0Sec + f * S.expSec;
   fr.expSec = S.expSec;
   fr.stageXUm = ScopeSpecGet(spec, "x");
   fr.stageYUm = ScopeSpecGet(spec, "y");
   const double z = ScopeSpecGet(spec, "z");
   double zf = z;
   if (S.driftOn)
   {
      const auto& d = S.drift[static_cast<size_t>(f)];
      zf = z - d.z / 1000.0;
      fr.driftXNm = d.x;
      fr.driftYNm = d.y;
      fr.driftZNm = d.z;
   }
   fr.focusUm = z;
   fr.focusWorldUm = S.q.zRefUm + zf;
   if (gt->window.frames)   // (a movie in strips: the first strip's)
      gt->frames.push_back(fr);
   gt->frameBase++;
}
// Whether the thread's ground truth drops the frames (GroundTruth::framesUnused).
static bool GroundTruthNoPixels()
{
   const GroundTruth* gt = ActiveGroundTruth();
   return gt && gt->framesUnused;
}

// The lamp's photons per frame (BrightfieldFrames, the combined light): the
// image at the spec's focus (computed, or assembled by SetImageFromSources)
// times bf-photons-per-px-per-sec x exposure; a drifting sample: the
// fine-grid spectra on the drift's focus grid, a shifted, interpolated image
// per frame (JS brightfieldPhotons).
// A live host's lamp (2026-11-29; the adapter's live producer has done both since 2026-10-07, the viewer's LiveScope
// rendered the scene at every frame's own pose and focus):
// - under drift the BrightField scene stays at an anchor pose (a new one when the field is 1 um from it) and a frame
//   is its fine-grid image shifted by the rest (TransmittedDriftFrames; the focus on its 10 nm grid, interpolated) --
//   a field that creeps made the whole scene again every frame, ~3 s at 256 px in the viewer against ~20 ms still;
// - without drift the scene's images at the foci shown last are kept (kImages), and those a focus step is likely to
//   go to next can be made in the host's spare time (Ahead).
struct LiveLamp
{
   static constexpr size_t kImages = 8;
   // drift
   bool anchored = false;
   double ax = 0, ay = 0, baseFocus = 0;
   bool based = false;
   TransmittedDriftFrames frames;
   // still
   uint64_t version = 0;
   std::deque<std::pair<double, std::vector<float>>> images;   // (focus, transmitted), the newest first
   double lastFocus = std::numeric_limits<double>::quiet_NaN(), step = 0;
   bool still = false;
   double lastImageMs = 0;
   static LiveLamp& Get()
   {
      static LiveLamp l;
      return l;
   }
   const std::vector<float>* Find(double focus)
   {
      for (auto it = images.begin(); it != images.end(); ++it)
         if (std::fabs(it->first - focus) <= 1e-6)
         {
            std::rotate(images.begin(), it, it + 1);
            return &images.front().second;
         }
      return nullptr;
   }
   void Store(double focus, std::vector<float>&& img)
   {
      images.emplace_front(focus, std::move(img));
      while (images.size() > kImages)
         images.pop_back();
   }
   // The transmitted intensity (1 = the empty field) of the spec's frame. cache.mutex held.
   bool Trans(MovieCache& cache, const ScopeSpec& spec, const ScopeSetup& S, bool drifting, std::vector<float>& trans,
              std::string& err)
   {
      const double focus = S.q.zCullCentreUm;
      if (drifting)
      {
         still = false;
         const double px = ScopeSpecGet(spec, "x"), py = ScopeSpecGet(spec, "y");
         if (!anchored || std::fabs(px - ax) > 1.0 || std::fabs(py - ay) > 1.0)
         {
            anchored = true;
            ax = px;
            ay = py;
         }
         ScopeSpec at = spec;
         at["x"] = ax;
         at["y"] = ay;
         BrightfieldSpec bs;
         if (!ScopeBrightfieldSpec(at, bs, err))
            return false;
         // (room for the shift: the anchor's 1 um and a pixel)
         bs.marginUm = bs.Resolved().marginUm + 1.0 + ScopeSpecGet(spec, "pixel-nm") / 1000.0;
         if (!cache.brightfield.Update(cache.source, bs, cache.version, err))
            return false;
         if (!based || std::fabs(baseFocus - focus) > 19.0)
         {
            DriftBounds zb;
            zb.zLo = -20000.0;
            zb.zHi = 20000.0;
            frames.Begin(zb, std::vector<double>(1, focus));
            baseFocus = focus;
            based = true;
         }
         // The frame's focus is the base's less dz: the sample dz higher.
         DriftNm rest;
         rest.x = (ax - px) * 1000.0;
         rest.y = (ay - py) * 1000.0;
         rest.z = (baseFocus - focus) * 1000.0;
         if (!frames.Ensure(cache.brightfield, 0, rest.z, err))
            return false;
         frames.Image(cache.brightfield, 0, rest, trans);
         return true;
      }
      anchored = false;
      based = false;
      BrightfieldSpec bs;
      if (!ScopeBrightfieldSpec(spec, bs, err) || !cache.brightfield.Update(cache.source, bs, cache.version, err))
         return false;
      if (version != cache.brightfield.Version())
      {
         images.clear();
         version = cache.brightfield.Version();
      }
      still = true;
      if (!(std::fabs(focus - lastFocus) <= 1e-6))
      {
         if (lastFocus == lastFocus)
            step = focus - lastFocus;
         lastFocus = focus;
      }
      if (const std::vector<float>* have = Find(focus))
      {
         trans = *have;
         TimingLog("bf.focus-cached", 0.0);
         return true;
      }
      const auto t = TimingClock::now();
      if (!cache.brightfield.Image(focus, trans, err))
         return false;
      lastImageMs = 1000.0 * TimingSince(t);
      Store(focus, std::vector<float>(trans));
      return true;
   }
   // The foci a step is likely to go to next (on along the last step, back, two on), made while budgetMs lasts.
   // True when none is missing. cache.mutex held.
   bool Ahead(MovieCache& cache, double budgetMs)
   {
      if (!still || images.empty() || version != cache.brightfield.Version() || !(lastFocus == lastFocus))
         return true;
      const auto t0 = TimingClock::now();
      const double s = step != 0.0 ? step : 0.5;
      for (double k : { 1.0, -1.0, 2.0, -2.0, 3.0 })
      {
         const double f = lastFocus + k * s;
         bool have = false;
         for (const auto& e : images)
            have = have || std::fabs(e.first - f) <= 1e-6;
         if (have)
            continue;
         const double left = budgetMs - 1000.0 * TimingSince(t0);
         if (!(left > 0) || left < 0.6 * lastImageMs)
         {
            lastImageMs *= 0.7;
            return false;
         }
         const auto t = TimingClock::now();
         std::vector<float> img;
         std::string err;
         if (!cache.brightfield.Image(f, img, err))
            return true;
         lastImageMs = 1000.0 * TimingSince(t);
         TimingLog("bf.prefetch-image", TimingSince(t));
         // (behind the image shown: the newest stays the frame's)
         images.insert(images.begin() + 1, std::make_pair(f, std::move(img)));
         while (images.size() > kImages)
            images.pop_back();
      }
      return true;
   }
};

struct BrightfieldPhotons
{
   TransmittedDriftFrames driftFrames;
   std::vector<float> trans, photons;
   double flux = 0.0;
   bool drift = false;

   // A live host's frame (LiveLamp): the scene updated there, one frame.
   bool BeginLive(const ScopeSpec& spec, const ScopeSetup& S, MovieCache& cache, bool drifting, std::string& err)
   {
      auto tPhase = TimingClock::now();
      drift = false;
      if (!LiveLamp::Get().Trans(cache, spec, S, drifting, trans, err))
         return false;
      TimingLog("bf.image", TimingSince(tPhase));
      flux = std::max(0.0, ScopeSpecGet(spec, "bf-photons-per-px-per-sec")) * S.expSec;
      photons.resize(trans.size());
      for (size_t i = 0; i < trans.size(); ++i)
         photons[i] = static_cast<float>(trans[i] * flux);
      return true;
   }

   bool Begin(const ScopeSpec& spec, const ScopeSetup& S, BrightfieldScene& scene, std::string& err)
   {
      const double focusUm = S.q.zCullCentreUm;
      auto tPhase = TimingClock::now();
      drift = S.driftOn;
      if (drift)
      {
         driftFrames.Begin(S.driftRange, std::vector<double>(1, focusUm));
         if (!driftFrames.Refresh(scene, 0, err))
            return false;
      }
      else if (!scene.Image(focusUm, trans, err))
         return false;
      TimingLog("bf.image", TimingSince(tPhase));
      flux = std::max(0.0, ScopeSpecGet(spec, "bf-photons-per-px-per-sec")) * S.expSec;
      photons.resize(trans.size());
      for (size_t i = 0; i < trans.size(); ++i)
         photons[i] = static_cast<float>(trans[i] * flux);
      return true;
   }
   // Frame f's photons (valid until the next call).
   const std::vector<float>& At(BrightfieldScene& scene, const ScopeSetup& S, long f)
   {
      if (drift)
      {
         driftFrames.Image(scene, 0, S.drift[static_cast<size_t>(f)], trans);
         photons.resize(trans.size());
         for (size_t i = 0; i < trans.size(); ++i)
            photons[i] = static_cast<float>(trans[i] * flux);
      }
      return photons;
   }
};

// The frames of a BrightField movie from its scene: the lamp's photons, then
// the camera noise per frame.
static bool BrightfieldFrames(const ScopeSpec& spec, const ScopeSetup& S, const BrightfieldSpec& bs,
                              BrightfieldScene& scene, std::chrono::steady_clock::time_point t0,
                              unsigned long spawns0,
                              const std::function<bool(long, const std::vector<uint16_t>&)>& onFrame,
                              ScopeMovieInfo& info, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   const SimulationParams& p = S.p;
   const double focusUm = S.q.zCullCentreUm;
   BrightfieldPhotons lamp;
   if (!lamp.Begin(spec, S, scene, err))
      return false;
   const unsigned W = S.W, H = S.H;
   const long N = S.N;
   const double flux = lamp.flux;
   const BrightfieldQuality q = bs.Resolved();
   info.width = W;
   info.height = H;
   info.frames = N;
   info.querySec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
   char desc[768];
   std::snprintf(desc, sizeof desc,
                 "insiliscope modality=BrightField seed=%ld world_seed=%u x=%g y=%g z=%g size=%u pixel_nm=%g "
                 "exposure_ms=%g frames=%ld focus_um=%g quality=%d sources=%d upscale=%d sub=%d slices=%d grid=%ux%u "
                 "na=%g condenser_na=%g lambda_nm=%g n_medium=%g n_cytoplasm=%g n_nucleus=%g n_microtubule=%g "
                 "absorption_per_um=%g photons_per_px=%.4g drift_xy=%g drift_z=%g",   // (no times: the same file every run)
                 S.seed, S.cf.seed, O("x"), O("y"), O("z"), W, p.pixelSizeNm, S.expSec * 1000, N, focusUm, bs.quality,
                 scene.Sources(), q.upscale, q.sub, scene.Slices(), scene.GridNx(), scene.GridNy(), bs.na,
                 bs.condenserNa, bs.wavelengthNm, bs.nMedium, bs.nCytoplasm, bs.nNucleus, bs.nMicrotubule,
                 bs.absorptionPerUm, flux, p.drift.xyNmPerSqrtSec, p.drift.zNmPerSqrtSec);
   info.description = desc;
   DriftInfo(S, info);
   const std::shared_ptr<const NoiseSetup> noiseKept = SharedNoise(S.seed, W, H, S.sensorH, S.rowY0, S.window, p);
   const NoiseSetup& noise = *noiseKept;
   std::vector<uint16_t> adu;
   TimingSum tNoise, tWrite;
   for (long f = 0; f < N; f++)
   {
      const std::vector<float>& photons = lamp.At(scene, S, f);
      tNoise.Start();
      // (The frames go one by one: each one's noise in row bands on all cores; the draws are per pixel, the same.)
      ApplyNoiseChain(photons, adu, W, H, p.Camera(), noise.offsetMap, noise.gainMap, noise.rnMap, noise.noiseSeed,
                      static_cast<uint32_t>(f), true, noise.pixelBase);
      tNoise.Stop();
      tWrite.Start();
      GroundTruthPlainFrame(S, spec, f);
      const bool more = onFrame(f, adu);
      tWrite.Stop();
      if (!more)
         break;
   }
   info.totalSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
   tNoise.Log("bf.frame.noise");
   tWrite.Log("bf.frame.onFrame");
   if (TimingEnabled())
   {
      char b[96];
      std::snprintf(b, sizeof b, "ParallelFor spawns %lu", ParallelForSpawns().load() - spawns0);
      TimingLog("bf.total", info.totalSec, b);
   }
   return true;
}

bool RenderBrightfieldMovie(const ScopeSpec& spec,
                            const std::function<bool(long, const std::vector<uint16_t>&)>& onFrame,
                            ScopeMovieInfo& info, std::string& err)
{
   const auto t0 = std::chrono::steady_clock::now();
   ScopeSetup S;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   MovieCache& cache = SharedMovieCache();
   std::lock_guard<std::mutex> lock(cache.mutex);
   if (!ConfigureShared(cache, S.cf, err))
      return false;
   BrightfieldSpec bs;
   if (!ScopeBrightfieldSpec(spec, bs, err))
      return false;
   const unsigned long spawns0 = ParallelForSpawns().load();
   const auto tPhase = TimingClock::now();
   if (!cache.brightfield.Update(cache.source, bs, cache.version, err))
      return false;
   TimingLog("bf.scene-update", TimingSince(tPhase));
   return BrightfieldFrames(spec, S, bs, cache.brightfield, t0, spawns0, onFrame, info, err);
}

struct BrightfieldMovie::Impl
{
   ScopeSpec spec;
   ScopeSetup S;
   BrightfieldSpec bs;
   MovieCache* cache = nullptr;           // Begin: the shared scene, under lock
   std::unique_lock<std::mutex> lock;
   BrightfieldScene own;                  // BeginFromPhase: a scene of this object alone
   BrightfieldScene* scene = nullptr;
   std::chrono::steady_clock::time_point t0;
   unsigned long spawns0 = 0;
};

BrightfieldMovie::BrightfieldMovie() : impl_(new Impl) {}
BrightfieldMovie::~BrightfieldMovie() = default;

bool BrightfieldMovie::Begin(const ScopeSpec& spec, bool deferSources, std::string& err)
{
   Impl& m = *impl_;
   m.t0 = std::chrono::steady_clock::now();
   m.spec = spec;
   if (!MakeScopeSetup(spec, m.S, err) || !ScopeBrightfieldSpec(spec, m.bs, err))
      return false;
   m.cache = &SharedMovieCache();
   m.lock = std::unique_lock<std::mutex>(m.cache->mutex);
   if (!ConfigureShared(*m.cache, m.S.cf, err))
      return false;
   m.spawns0 = ParallelForSpawns().load();
   const auto tPhase = TimingClock::now();
   if (!m.cache->brightfield.Update(m.cache->source, m.bs, m.cache->version, deferSources, err))
      return false;
   TimingLog("bf.scene-update", TimingSince(tPhase));
   m.scene = &m.cache->brightfield;
   return true;
}

bool BrightfieldMovie::BeginFromPhase(const ScopeSpec& spec, int slices, double zTopUm, double objectZUm,
                                      const std::vector<float>& phase, const std::vector<float>& atten,
                                      std::string& err)
{
   Impl& m = *impl_;
   m.t0 = std::chrono::steady_clock::now();
   m.spec = spec;
   if (!MakeScopeSetup(spec, m.S, err) || !ScopeBrightfieldSpec(spec, m.bs, err))
      return false;
   if (!m.own.UpdateFromPhase(m.bs, slices, zTopUm, objectZUm, phase, atten, true, err))
      return false;
   m.scene = &m.own;
   return true;
}

unsigned BrightfieldMovie::Width() const { return impl_->S.W; }
unsigned BrightfieldMovie::Height() const { return impl_->S.H; }
long BrightfieldMovie::Frames() const { return impl_->S.N; }
int BrightfieldMovie::Sources() const { return impl_->scene ? impl_->scene->Sources() : 0; }
int BrightfieldMovie::Slices() const { return impl_->scene ? impl_->scene->Slices() : 0; }
unsigned BrightfieldMovie::GridNx() const { return impl_->scene ? impl_->scene->GridNx() : 0; }
unsigned BrightfieldMovie::GridNy() const { return impl_->scene ? impl_->scene->GridNy() : 0; }
double BrightfieldMovie::ZTopUm() const { return impl_->scene ? impl_->scene->ZTopUm() : 0.0; }
double BrightfieldMovie::ObjectZUm() const { return impl_->scene ? impl_->scene->ObjectZUm() : 0.0; }
const std::vector<float>& BrightfieldMovie::Phase() const
{
   static const std::vector<float> none;
   return impl_->scene ? impl_->scene->Phase() : none;
}
const std::vector<float>& BrightfieldMovie::Atten() const
{
   static const std::vector<float> none;
   return impl_->scene ? impl_->scene->Atten() : none;
}

bool BrightfieldMovie::SourceImage(int s, std::vector<float>& out, std::string& err)
{
   if (!impl_->scene)
   {
      err = "BrightField: not begun.";
      return false;
   }
   return impl_->scene->SourceImageAt(impl_->S.q.zCullCentreUm, s, out, err);
}

bool BrightfieldMovie::SetSourceImages(const float* slots)
{
   return impl_->scene && impl_->scene->SetImageFromSources(impl_->S.q.zCullCentreUm, slots);
}

bool BrightfieldMovie::ImageCached() const
{
   return impl_->scene && impl_->scene->HasImage(impl_->S.q.zCullCentreUm);
}

bool BrightfieldMovie::Render(const std::function<bool(long, const std::vector<uint16_t>&)>& onFrame,
                              ScopeMovieInfo& info, std::string& err)
{
   Impl& m = *impl_;
   if (!m.scene)
   {
      err = "BrightField: not begun.";
      return false;
   }
   return BrightfieldFrames(m.spec, m.S, m.bs, *m.scene, m.t0, m.spawns0, onFrame, info, err);
}

namespace {

void AppendNum(std::string& s, double v)
{
   char b[32];
   std::snprintf(b, sizeof b, "%.4f", v);
   s += b;
}

} // namespace

bool ScopeGeometryJson(const ScopeSpec& spec, double sizeUm, bool detail, std::string& json, std::string& err)
{
   ScopeSetup S;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   SampleSource source;
   if (!source.Configure(S.cf, err))
      return false;
   IscWorld* w = source.World();
   const double cx = ScopeSpecGet(spec, "x"), cy = ScopeSpecGet(spec, "y"), h = std::max(0.1, sizeUm) / 2;
   const double x0 = cx - h, y0 = cy - h, x1 = cx + h, y1 = cy + h;
   std::vector<double> cells(static_cast<size_t>(ISC_CELL_STRIDE) * 256);
   int32_t n = isc_cells_in_window(w, x0, y0, x1, y1, cells.data(), 256);
   if (n > 256)
   {
      cells.resize(static_cast<size_t>(ISC_CELL_STRIDE) * n);
      n = isc_cells_in_window(w, x0, y0, x1, y1, cells.data(), n);
   }
   if (n < 0)
   {
      err = "cell query failed";
      return false;
   }
   json.clear();
   json += "{\"specimen\":" + std::to_string(ScopeSpecimen(spec)) + ",\"x0\":";
   AppendNum(json, x0);
   json += ",\"y0\":";
   AppendNum(json, y0);
   json += ",\"x1\":";
   AppendNum(json, x1);
   json += ",\"y1\":";
   AppendNum(json, y1);
   json += ",\"cells\":[";
   std::vector<double> buf;
   std::vector<int32_t> lens;
   for (int32_t i = 0; i < n; ++i)
   {
      const double* c = cells.data() + static_cast<size_t>(i) * ISC_CELL_STRIDE;
      // cx, cy, x, y, packRot, rOuter, height, nucOffX, nucOffY, nucRot, nucLong, nucShort, nucHeight, nucZ
      const int32_t ccx = static_cast<int32_t>(c[0]), ccy = static_cast<int32_t>(c[1]);
      const double px = c[2], py = c[3], rot = c[4], cr = std::cos(rot), sr = std::sin(rot);
      auto toWorld = [&](double lx, double ly, double& wx, double& wy) {
         wx = px + lx * cr - ly * sr;
         wy = py + lx * sr + ly * cr;
      };
      double wx, wy;
      if (i)
         json += ',';
      json += "{\"x\":";
      AppendNum(json, px);
      json += ",\"y\":";
      AppendNum(json, py);
      json += ",\"height\":";
      AppendNum(json, c[6]);
      // Footprint outline.
      const int32_t no = isc_cell_outline(w, ccx, ccy, nullptr, 0);
      buf.assign(static_cast<size_t>(std::max(0, no)) * 2, 0.0);
      if (no > 0)
         isc_cell_outline(w, ccx, ccy, buf.data(), no);
      json += ",\"outline\":[";
      for (int32_t k = 0; k < no; ++k)
      {
         toWorld(buf[2 * k], buf[2 * k + 1], wx, wy);
         json += k ? ",[" : "[";
         AppendNum(json, wx);
         json += ',';
         AppendNum(json, wy);
         json += ']';
      }
      json += "],\"nucleus\":{\"x\":";
      toWorld(c[7], c[8], wx, wy);
      AppendNum(json, wx);
      json += ",\"y\":";
      AppendNum(json, wy);
      json += ",\"rot\":";
      AppendNum(json, c[9] + rot);
      json += ",\"long\":";
      AppendNum(json, c[10]);
      json += ",\"short\":";
      AppendNum(json, c[11]);
      json += ",\"height\":";
      AppendNum(json, c[12]);
      json += ",\"z\":";
      AppendNum(json, c[13]);
      json += '}';
      if (detail)
      {
         // Cytoplasm height mesh: (rings+1) x n vertices x, y, h.
         int32_t dims[2] = { 0, 0 };
         int32_t nv = isc_cell_mesh(w, ccx, ccy, dims, nullptr, 0);
         buf.assign(static_cast<size_t>(std::max(0, nv)) * 3, 0.0);
         if (nv > 0)
            nv = isc_cell_mesh(w, ccx, ccy, dims, buf.data(), nv);
         json += ",\"mesh\":{\"rings\":" + std::to_string(dims[0]) + ",\"n\":" + std::to_string(dims[1]) + ",\"v\":[";
         for (int32_t k = 0; k < nv; ++k)
         {
            toWorld(buf[3 * k], buf[3 * k + 1], wx, wy);
            json += k ? ",[" : "[";
            AppendNum(json, wx);
            json += ',';
            AppendNum(json, wy);
            json += ',';
            AppendNum(json, buf[3 * k + 2]);
            json += ']';
         }
         json += "]}";
         // Microtubule centrelines.
         int32_t totalPts = 0;
         const int32_t nMt = isc_cell_microtubules(w, ccx, ccy, nullptr, 0, nullptr, 0, &totalPts);
         buf.assign(static_cast<size_t>(std::max(0, totalPts)) * 3, 0.0);
         lens.assign(static_cast<size_t>(std::max(0, nMt)), 0);
         if (nMt > 0)
            isc_cell_microtubules(w, ccx, ccy, buf.data(), totalPts, lens.data(), nMt, &totalPts);
         json += ",\"mts\":[";
         size_t p = 0;
         for (int32_t m = 0; m < nMt; ++m)
         {
            json += m ? ",[" : "[";
            for (int32_t k = 0; k < lens[static_cast<size_t>(m)]; ++k, ++p)
            {
               toWorld(buf[3 * p], buf[3 * p + 1], wx, wy);
               json += k ? ",[" : "[";
               AppendNum(json, wx);
               json += ',';
               AppendNum(json, wy);
               json += ',';
               AppendNum(json, buf[3 * p + 2]);
               json += ']';
            }
            json += ']';
         }
         json += ']';
         // Nuclear pores (isc_cell_npcs): centre x, y, z, the outward normal and e1, in world um / unit vectors.
         std::vector<double> pores(static_cast<size_t>(ISC_NPC_STRIDE) * 1024);
         int32_t np = isc_cell_npcs(w, ccx, ccy, pores.data(), 1024);
         if (np > 1024)
         {
            pores.resize(static_cast<size_t>(ISC_NPC_STRIDE) * np);
            np = isc_cell_npcs(w, ccx, ccy, pores.data(), np);
         }
         json += ",\"npcs\":[";
         for (int32_t k = 0; k < np; ++k)
         {
            const double* q = pores.data() + static_cast<size_t>(k) * ISC_NPC_STRIDE;
            double v[ISC_NPC_STRIDE];
            toWorld(q[0], q[1], v[0], v[1]);
            v[2] = q[2];
            for (int a = 3; a < ISC_NPC_STRIDE; a += 3)   // directions: the rotation only
            {
               v[a] = q[a] * cr - q[a + 1] * sr;
               v[a + 1] = q[a] * sr + q[a + 1] * cr;
               v[a + 2] = q[a + 2];
            }
            json += k ? ",[" : "[";
            for (int a = 0; a < ISC_NPC_STRIDE; ++a)
            {
               if (a)
                  json += ',';
               AppendNum(json, v[a]);
            }
            json += ']';
         }
         json += ']';
      }
      json += '}';
   }
   json += ']';
   // The DNA-origami molecules (a nanoruler world; none in a cell field): isc_origami_in_window's row, the bent
   // outline, and with detail every designed strand: k, n, x, y, z (world um), the straight-frame x, y, h and the bent
   // X, Y (nm), fluorescent (0/1 under the label).
   std::vector<double> mols(static_cast<size_t>(ISC_ORIGAMI_STRIDE) * 256);
   int32_t nm = isc_origami_in_window(w, x0, y0, x1, y1, mols.data(), 256);
   if (nm > 256)
   {
      mols.resize(static_cast<size_t>(ISC_ORIGAMI_STRIDE) * nm);
      nm = isc_origami_in_window(w, x0, y0, x1, y1, mols.data(), nm);
   }
   if (nm < 0)
   {
      err = "origami query failed";
      return false;
   }
   json += ",\"origami\":[";
   for (int32_t i = 0; i < nm; ++i)
   {
      const double* m = mols.data() + static_cast<size_t>(i) * ISC_ORIGAMI_STRIDE;
      const int32_t tx = static_cast<int32_t>(m[0]), ty = static_cast<int32_t>(m[1]), mi = static_cast<int32_t>(m[2]);
      static const char* const kKeys[ISC_ORIGAMI_STRIDE] = { "tx", "ty", "i", "design", "x", "y", "yaw", "roll",
                                                              "endAngle", "fold" };
      json += i ? ",{" : "{";
      for (int k = 0; k < ISC_ORIGAMI_STRIDE; ++k)
      {
         json += k ? ",\"" : "\"";
         json += kKeys[k];
         json += "\":";
         AppendNum(json, m[k]);
      }
      constexpr int32_t kPerSide = 48;
      std::vector<double> o(static_cast<size_t>(4 * (kPerSide + kPerSide / 4)));
      const int32_t no = isc_origami_outline(w, tx, ty, mi, kPerSide, o.data(), static_cast<int32_t>(o.size() / 2));
      json += ",\"outline\":[";
      for (int32_t k = 0; k < no; ++k)
      {
         json += k ? ",[" : "[";
         AppendNum(json, o[2 * static_cast<size_t>(k)]);
         json += ',';
         AppendNum(json, o[2 * static_cast<size_t>(k) + 1]);
         json += ']';
      }
      json += ']';
      if (detail)
      {
         const int32_t ns = isc_origami_sites(w, tx, ty, mi, nullptr, 0);
         buf.assign(static_cast<size_t>(std::max(0, ns)) * ISC_ORIGAMI_SITE_STRIDE, 0.0);
         if (ns > 0)
            isc_origami_sites(w, tx, ty, mi, buf.data(), ns);
         json += ",\"sites\":[";
         for (int32_t k = 0; k < ns; ++k)
         {
            json += k ? ",[" : "[";
            for (int f = 0; f < ISC_ORIGAMI_SITE_STRIDE; ++f)
            {
               if (f)
                  json += ',';
               AppendNum(json, buf[static_cast<size_t>(k) * ISC_ORIGAMI_SITE_STRIDE + f]);
            }
            json += ']';
         }
         json += ']';
      }
      json += '}';
   }
   json += "]}";
   return true;
}

// ---- the memory estimate (ScopeMovie.h EstimateScopeMemory) ----
namespace {
// Fitted to measured peaks (private bytes, cli, 12 threads, 2026-11-18; spec/ALGORITHM.md "Memory estimate"), each on
// the high side: the default DNA-PAINT scene took ~30 (1024 px), 35 (2048 x 1152) and 43 (2048 px) bytes per dye
// beyond its kernels, a WideField label ~20, BrightField ~300-540 per pixel at quality 3.
constexpr double kEstBaseBytes = 0.40e9;           // the process, the world, the tables
constexpr double kEstKernelBytes = 0.40e9;         // one labelled target's PSF stack and its splat sums
constexpr double kEstBlinkDyeBytes = 39;           // a dye of a blink mode (DNA-PAINT, dSTORM, PALM) in the core (55 less
                                                   // the 16 the dye record lost, 2026-11-27: 32 -> 16 bytes)
constexpr double kEstContinuousDyeBytes = 25;      // a WideField dye: the core's and the dye index's
constexpr double kEstPixelBytes = 16;              // per pixel: noise maps, background map
constexpr double kEstFramePixelBytes = 14;         // per pixel and frame in flight: photons and ADU
constexpr double kEstWidefieldCellBytes = 600;     // per mean-field grid cell of a WideField target: spectra, images
constexpr double kEstBrightfieldCellBytes = 220;   // per BrightField grid cell, plus 5 per condenser source
constexpr double kEstSampleUm = 10;                // the dye count's sample windows: side, um
constexpr int kEstSamplesPerAxis = 4;              // ... and how many along x and y
// A movie's blink (2026-11-20, the viewer module's heap): the host's event (88 bytes) and its group's copy, the core's
// schedule, the query rows (80 x 1.25) while they are read; on the high side.
constexpr double kEstEventBytes = 300;
constexpr double kEstEventSpanSec = 20;            // the blinks counted over at most this much of the movie, scaled
} // namespace

bool EstimateScopeMemory(const ScopeSpec& spec, int framesInFlight, ScopeMemoryEstimate& out, std::string& err,
                         bool movieEvents)
{
   out = ScopeMemoryEstimate();
   ScopeSetup S;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   out.w = S.W;
   out.h = S.H;
   const double px = static_cast<double>(S.W) * S.H;
   bool epi = false, trans = false;
   ScopeLights(spec, epi, trans);
   out.baseBytes = kEstBaseBytes;
   out.imageBytes = px * (kEstPixelBytes + kEstFramePixelBytes * std::max(1, framesInFlight));
   if (trans)
   {
      BrightfieldSpec bs;
      if (ScopeBrightfieldSpec(spec, bs, err))
      {
         const double up = BrightfieldScene::UpscaleFor(bs);
         out.sceneBytes += px * up * up * (kEstBrightfieldCellBytes + 5.0 * bs.Resolved().sources);
      }
   }
   if (!epi)
      return true;
   // The BFP light maps: their volumes (computed here, memoized: the render takes the same).
   if (S.excite.Maps())
      out.sceneBytes += static_cast<double>(S.excite.Maps()->Bytes());
   // The labelled targets: a PSF stack each, their dyes counted by kind.
   int blinkMask = 0, contMask = 0, kernels = 0;
   for (size_t s = 0; s < S.labels.size(); ++s)
   {
      if (!S.Mounted(static_cast<int>(s)) || S.labels[s].off)
         continue;
      ++kernels;
      if (S.labels[s].mode == MODE_WIDEFIELD)
      {
         contMask |= 1 << s;
         const double up = std::max(1.0, ScopeSpecGet(spec, "wf-upscale"));
         out.sceneBytes += px * up * up * kEstWidefieldCellBytes;
      }
      else
         blinkMask |= 1 << s;
   }
   out.kernelBytes = kernels * kEstKernelBytes;
   const double x0 = S.q.x0Um, y0 = S.q.y0Um, x1 = S.q.x1Um, y1 = S.q.y1Um;
   out.fieldUm2 = std::max(0.0, x1 - x0) * std::max(0.0, y1 - y0);
   if (!(blinkMask | contMask) || !(out.fieldUm2 > 0))
      return true;
   // A world of its own, not the shared cache's: a live frame holds that one's lock for its whole render (minutes at
   // the largest fields), and the check is to come before. It keeps only the sample windows' cells and dyes.
   static std::mutex estMutex;
   static SampleSource estSource;
   // The last count's density, kept while the world and the labels stay, and the field's size while the field is
   // counted whole (a change of the exposure, the light or the camera, a stage move, or a strip height tried by
   // ScopeStripRows, is checked again at no cost; the cell field is taken as uniform at the field's scale, as the
   // sample windows take it).
   struct DensityMemo
   {
      bool have = false;
      SampleSettings cf;
      int blinkMask = 0, contMask = 0;
      double wUm = 0, hUm = 0, perUm2[2] = { 0, 0 };
   };
   static DensityMemo memo;
   std::lock_guard<std::mutex> lock(estMutex);
   const double inf = std::numeric_limits<double>::infinity();
   const double span = kEstSamplesPerAxis * kEstSampleUm;
   const bool sampled = (x1 - x0) * (y1 - y0) > span * span;
   const double wUm = sampled ? -1 : x1 - x0, hUm = sampled ? -1 : y1 - y0;
   // The rect itself when it is small, else a grid of sample windows (the core makes every dye of a window it counts:
   // a whole 4096 px field would be the very cost the estimate is to avoid); fn(a0, b0, a1, b1) on each.
   auto samples = [&](const std::function<void(double, double, double, double)>& fn) {
      if ((x1 - x0) * (y1 - y0) <= span * span)
         return fn(x0, y0, x1, y1);
      const int nx = std::max(1, std::min(kEstSamplesPerAxis, static_cast<int>(std::ceil((x1 - x0) / kEstSampleUm))));
      const int ny = std::max(1, std::min(kEstSamplesPerAxis, static_cast<int>(std::ceil((y1 - y0) / kEstSampleUm))));
      const double sx = std::min(kEstSampleUm, (x1 - x0) / nx), sy = std::min(kEstSampleUm, (y1 - y0) / ny);
      for (int j = 0; j < ny; ++j)
         for (int i = 0; i < nx; ++i)
         {
            const double cx = x0 + (i + 0.5) * (x1 - x0) / nx, cy = y0 + (j + 0.5) * (y1 - y0) / ny;
            fn(cx - sx / 2, cy - sy / 2, cx + sx / 2, cy + sy / 2);
         }
   };
   // The movie's blinks (movieEvents): counted in the sample windows over its first kEstEventSpanSec at the uniform
   // clock (no light map: the DNA-PAINT binding runs on the sample's time alone, and a beam lights the field's middle
   // at most at its centre's rate), in the movie's z range, scaled to the field and the movie's length.
   struct EventMemo
   {
      bool have = false;
      SampleSettings cf;
      int blinkMask = 0;
      double wUm = 0, hUm = 0, t0 = 0, sampled = 0, zLo = 0, zHi = 0, perUm2 = 0;
   };
   static EventMemo em;
   const bool wantEvents = movieEvents && blinkMask && S.N > 0 && S.q.frameSec > 0;
   const double t0 = S.q.tSec, length = S.N * S.q.frameSec, evSpan = std::min(length, kEstEventSpanSec);
   const double zLo = S.q.zHalfRangeUm > 0 ? S.q.zCullCentreUm - S.q.zHalfRangeUm : -inf;
   const double zHi = S.q.zHalfRangeUm > 0 ? S.q.zCullCentreUm + S.q.zHalfRangeUm : inf;
   const bool needEvents =
      wantEvents && !(em.have && em.cf.SameWorld(S.cf) && em.cf.SameLabels(S.cf) && em.blinkMask == blinkMask &&
                      em.wUm == wUm && em.hUm == hUm && em.t0 == t0 && em.sampled == evSpan && em.zLo == zLo &&
                      em.zHi == zHi);
   const bool needDyes = !(memo.have && memo.cf.SameWorld(S.cf) && memo.cf.SameLabels(S.cf) &&
                           memo.blinkMask == blinkMask && memo.contMask == contMask && memo.wUm == wUm && memo.hUm == hUm);
   if (needDyes || needEvents)
   {
      if (!estSource.Configure(S.cf, err))
         return false;
      // One pass over the windows: a window's blinks are queried while its dyes are in the world's cache (a second
      // pass made them again: the viewer's 1600 px plan took ~100 s).
      const auto tCount = TimingClock::now();
      double counted[2] = { 0, 0 }, events = 0, sampledUm2 = 0;
      samples([&](double a0, double b0, double a1, double b1) {
         float one = 0;
         const int masks[2] = { blinkMask, contMask };
         if (needDyes)
            for (int k = 0; k < 2; ++k)
               if (masks[k])
               {
                  const long n = estSource.Density3d(a0, b0, a1, b1, -inf, inf, 1, 1, 1, masks[k], &one);
                  if (n > 0)
                     counted[k] += static_cast<double>(n);
               }
         if (needEvents)
         {
            const int32_t k = isc_events_in_window(estSource.World(), a0, b0, a1, b1, zLo, zHi, t0, t0 + evSpan, nullptr, 0);
            if (k > 0)
               events += k;
         }
         sampledUm2 += (a1 - a0) * (b1 - b0);
      });
      TimingLog("mem.estimate-dyes", TimingSince(tCount));
      // The sample windows' dyes let go (the render's world is another; a heap that never shrinks in the viewer).
      estSource.TrimDyeCache(x0, y0);
      if (needDyes)
      {
         memo.have = true;
         memo.cf = S.cf;
         memo.blinkMask = blinkMask;
         memo.contMask = contMask;
         memo.wUm = wUm;
         memo.hUm = hUm;
         for (int k = 0; k < 2; ++k)
            memo.perUm2[k] = sampledUm2 > 0 ? counted[k] / sampledUm2 : 0.0;
      }
      if (needEvents)
         em = EventMemo{ true, S.cf, blinkMask, wUm, hUm, t0, evSpan, zLo, zHi, sampledUm2 > 0 ? events / sampledUm2 : 0.0 };
   }
   out.dyes = (memo.perUm2[0] + memo.perUm2[1]) * out.fieldUm2;
   out.dyeBytes = out.fieldUm2 * (memo.perUm2[0] * kEstBlinkDyeBytes + memo.perUm2[1] * kEstContinuousDyeBytes);
   if (wantEvents)
   {
      out.events = em.perUm2 * out.fieldUm2 * (length / evSpan);
      out.eventBytes = out.events * kEstEventBytes;
   }
   return true;
}

std::string ScopeMemoryRefusal(const ScopeSpec& spec, int framesInFlight)
{
   const double budget = MemoryBudgetBytes();
   if (!(budget > 0))
      return std::string();
   // A small field is not estimated (2026-11-29, the user's choice: 512 px a side and below; here also at most
   // kNoEstimateUm across, so a coarse pixel's wide field is still checked): the estimate counts the dyes in sample
   // windows of a world of its own, 0.12-0.7 s before every cold movie, and such a field's few GB at most are not
   // what the check is for.
   {
      constexpr unsigned kNoEstimatePx = 512;
      constexpr double kNoEstimateUm = 64.0;
      unsigned W = 0, H = 0;
      ScopeSensorDims(spec, W, H);
      const double um = ScopeSpecGet(spec, "pixel-nm") / 1000.0;
      if (W <= kNoEstimatePx && H <= kNoEstimatePx && std::max(W, H) * um <= kNoEstimateUm)
         return std::string();
   }
   ScopeMemoryEstimate e;
   std::string err;
   if (!EstimateScopeMemory(spec, framesInFlight, e, err) || e.Total() <= budget)
      return std::string();
   // The largest square FOV within the budget: everything but the base and the kernels grows with the area.
   const double fixed = e.baseBytes + e.kernelBytes, perPx = (e.Total() - fixed) / (static_cast<double>(e.w) * e.h);
   const double side = perPx > 0 && budget > fixed ? std::floor(std::sqrt((budget - fixed) / perPx)) : 0.0;
   const double GB = 1e9;
   char b[640];
   std::snprintf(b, sizeof b,
                 "A %u x %u px field of view would need about %.1f GB of memory (labelled dyes %.1f GB: ~%.3g dyes in "
                 "the field; images %.1f GB; grids %.1f GB; PSF kernels %.1f GB); this PC has %.1f GB of RAM, of which "
                 "%.1f GB may be used. Make the field of view smaller (about %.0f x %.0f px fits here), or label fewer "
                 "targets or a lower labelling percentage.",
                 e.w, e.h, e.Total() / GB, e.dyeBytes / GB, e.dyes, e.imageBytes / GB, e.sceneBytes / GB,
                 e.kernelBytes / GB, PhysicalMemoryBytes() / GB, budget / GB, side, side);
   return b;
}


// prepare=1: the shared world (MovieCache) and, for Fluorescence, the PSF
// kernels of the labels' states (ComputePsfKernelCache's memo and, with
// disk-cache 2, its file), so a movie that follows finds both ready. No
// frames (JS renderScopeMovie's prepare).
static bool PrepareScope(const ScopeSpec& spec, ScopeMovieInfo& info, std::string& err)
{
   const auto t0 = std::chrono::steady_clock::now();
   ScopeSetup S;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   MovieCache& cache = SharedMovieCache();
   std::lock_guard<std::mutex> lock(cache.mutex);
   if (!ConfigureShared(cache, S.cf, err))
      return false;
   // The FOV's cells: packs (or takes from the block store) the blocks the
   // movie's query will touch. Assets and dyes stay with the movie (they
   // depend on its z range and labels).
   if (isc_cells_in_window(cache.source.World(), S.q.x0Um, S.q.y0Um, S.q.x1Um, S.q.y1Um, nullptr, 0) < 0)
   {
      err = "cell-field query failed";
      return false;
   }
   const double tWorld = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
   bool anyKernel = false;
   bool epi = false, trans = false;
   ScopeLights(spec, epi, trans);
   if (epi)
   {
      std::vector<double> lambdas;
      for (int s : S.mounted)
         for (const StatePhysics* st : { &S.labels[static_cast<size_t>(s)].main, &S.labels[static_cast<size_t>(s)].pre })
            if (st->emits && st->detectedFraction > 0)
               lambdas.push_back(KernelWavelengthNm(st->lambdaNm));
      SetPsfKernelMemoEntries(lambdas.size() + 1);
      for (double lambda : lambdas)
      {
         PsfKernelCache kernel;
         if (!ScopePsfKernel(spec, lambda, kernel, err))
            return false;
         anyKernel = anyKernel || kernel.valid;
      }
   }
   info = ScopeMovieInfo();
   info.width = S.W;
   info.height = S.H;
   info.frames = 0;
   info.querySec = tWorld;
   info.totalSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
   info.description = anyKernel ? "prepared GibsonLanniZernike" : "prepared Gaussian";
   return true;
}

bool PrefetchScope(const ScopeSpec& spec, double marginUm, double budgetMs, LightHistory* history,
                   const LightState* light)
{
   ScopeSetup S;
   std::string err;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   MovieCache& cache = SharedMovieCache();
   std::unique_lock<std::mutex> lock(cache.mutex, std::try_to_lock);
   if (!lock.owns_lock() || !cache.haveWorld || !cache.world.SameWorld(S.cf))
      return false;
   if (!history || !light)
      return cache.source.Prefetch(S.q, marginUm, budgetMs);
   // The history's map with the light there (the memo's other entry), each dye on its clock there.
   const double zLo = S.q.zHalfRangeUm > 0 ? S.q.zCullCentreUm - S.q.zHalfRangeUm : -1e3;
   const double zHi = S.q.zHalfRangeUm > 0 ? S.q.zCullCentreUm + S.q.zHalfRangeUm : 1e3;
   const double g = marginUm + kMapMarginUm;
   const auto tMap = TimingClock::now();
   const std::shared_ptr<const ClockMapView> map =
      history->BuildMap(spec, *light, S.q.x0Um - g, S.q.y0Um - g, S.q.x1Um + g, S.q.y1Um + g, zLo, zHi, err);
   TimingLog("prefetch.map", TimingSince(tMap));
   if (!map)
      return false;
   const auto tCore = TimingClock::now();
   const bool ok = cache.source.SetClockMap(&map->buffer) && cache.source.Prefetch(S.q, marginUm, budgetMs, true);
   cache.source.SetClockMap(nullptr);
   TimingLog("prefetch.core", TimingSince(tCore), (std::to_string(budgetMs) + " ms budget").c_str());
   return ok;
}

// The mean-field scenes' dye tiles around the FOV made ahead (PlaneConvolution::PrefetchTiles), in a live view's spare
// time. True when none is missing (or there is no scene of this world).
bool PrefetchScopeTiles(const ScopeSpec& spec, double marginUm, double budgetMs)
{
   const auto t0 = TimingClock::now();
   ScopeSetup S;
   std::string err;
   if (!MakeScopeSetup(spec, S, err))
      return true;
   MovieCache& cache = SharedMovieCache();
   std::unique_lock<std::mutex> lock(cache.mutex, std::try_to_lock);
   if (!lock.owns_lock() || !cache.haveWorld || !cache.world.SameWorld(S.cf))
      return true;
   bool all = true;
   for (auto& kv : cache.meanField)
   {
      if (!kv.second || !kv.second->has)
         continue;
      const double left = budgetMs - 1000.0 * TimingSince(t0);
      if (!(left > 0))
         return false;
      all = kv.second->scene.PrefetchTiles(cache.source, marginUm, left) && all;
   }
   // The free imager's background maps of the neighbouring foci, and the lamp's images at the foci a step goes to.
   double left = budgetMs - 1000.0 * TimingSince(t0);
   if (!(left > 0))
      return false;
   all = BgMapCache::Get().MakeWanted(left) && all;
   left = budgetMs - 1000.0 * TimingSince(t0);
   if (!(left > 0))
      return false;
   all = LiveLamp::Get().Ahead(cache, left) && all;
   return all;
}

// No light: the camera's noise on zero photons (dark current, read noise,
// offset; JS renderDarkMovie).
static bool RenderDarkMovie(const ScopeSpec& spec, const std::function<bool(long, const std::vector<uint16_t>&)>& onFrame,
                            ScopeMovieInfo& info, std::string& err)
{
   const auto t0 = std::chrono::steady_clock::now();
   ScopeSetup S;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   info = ScopeMovieInfo();
   info.width = S.W;
   info.height = S.H;
   info.frames = S.N;
   char desc[256];
   std::snprintf(desc, sizeof desc, "insiliscope light=none seed=%ld size=%u pixel_nm=%g exposure_ms=%g frames=%ld",
                 S.seed, S.W, S.p.pixelSizeNm, S.expSec * 1000, S.N);
   info.description = desc;
   const bool noPixels = GroundTruthNoPixels();
   std::shared_ptr<const NoiseSetup> noise;
   if (!noPixels)
      noise = SharedNoise(S.seed, S.W, S.H, S.sensorH, S.rowY0, S.window, S.p);
   const std::vector<float> photons(static_cast<size_t>(S.W) * S.H, 0.0f);
   std::vector<uint16_t> adu;
   if (noPixels)
      adu.assign(photons.size(), 0);
   for (long f = 0; f < S.N; f++)
   {
      if (!noPixels)
         ApplyNoiseChain(photons, adu, S.W, S.H, S.p.Camera(), noise->offsetMap, noise->gainMap, noise->rnMap,
                         noise->noiseSeed, static_cast<uint32_t>(f), false, noise->pixelBase);
      GroundTruthPlainFrame(S, spec, f);
      if (!onFrame(f, adu))
         break;
   }
   info.totalSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
   return true;
}

// Both lights (JS renderCombinedMovie): the fluorescence movie's photons (its
// noise chain runs at QE 1) plus the lamp's photons x the camera's QE at the
// lamp wavelength, then that one noise chain. The fluorescence movie holds
// the shared cache (world, BrightField scene) for this thread while it lives.
static bool RenderCombinedMovie(const ScopeSpec& spec,
                                const std::function<bool(long, const std::vector<uint16_t>&)>& onFrame,
                                ScopeMovieInfo& info, std::string& err, const ScopeProgress* progress)
{
   FluorescenceMovie fm;
   // A host that drops the frames (GroundTruth::framesUnused): the fluorescence alone, frames of zeros (the lamp's
   // light is in no ground-truth column).
   if (GroundTruthNoPixels())
      return fm.Begin(spec, false, err) && fm.Render(onFrame, info, err, progress);
   ScopeSetup S;
   BrightfieldSpec bs;
   if (!fm.Begin(spec, false, err) || !MakeScopeSetup(spec, S, err) || !ScopeBrightfieldSpec(spec, bs, err))
      return false;
   MovieCache& cache = SharedMovieCache();
   if (!cache.brightfield.Update(cache.source, bs, cache.version, err))
      return false;
   BrightfieldPhotons lamp;
   if (!lamp.Begin(spec, S, cache.brightfield, err))
      return false;
   const double qeLamp = SampleAt(S.lp.qe, ScopeSpecGet(spec, "bf-wavelength-nm"));
   const std::shared_ptr<const NoiseSetup> noiseKept = SharedNoise(S.seed, S.W, S.H, S.sensorH, S.rowY0, S.window, S.p);
   const NoiseSetup& noise = *noiseKept;
   const CameraNoiseParams cam = S.p.Camera();
   std::vector<float> sum;
   std::vector<uint16_t> adu;
   FluorescenceFrameOptions opt;
   opt.onPhotons = [&](long f, const std::vector<float>& fl) {
      const std::vector<float>& bf = lamp.At(cache.brightfield, S, f);
      sum.resize(fl.size());
      for (size_t i = 0; i < fl.size(); ++i)
         sum[i] = fl[i] + static_cast<float>(bf[i] * qeLamp);
      ApplyNoiseChain(sum, adu, S.W, S.H, cam, noise.offsetMap, noise.gainMap, noise.rnMap, noise.noiseSeed,
                      static_cast<uint32_t>(f), false, noise.pixelBase);
      return onFrame(f, adu);
   };
   if (!fm.Render(onFrame, info, err, progress, &opt))
      return false;
   char b[96];
   std::snprintf(b, sizeof b, " light=epi+trans bf_photons_per_px=%.4g bf_qe=%.4g", lamp.flux, qeLamp);
   info.description += b;
   return true;
}

bool RenderScopeMovie(const ScopeSpec& spec, const std::function<bool(long, const std::vector<uint16_t>&)>& onFrame,
                      ScopeMovieInfo& info, std::string& err, const ScopeProgress* progress)
{
   if (ScopeSpecGet(spec, "prepare") >= 1)
      return PrepareScope(spec, info, err);
   bool epi = false, trans = false;
   ScopeLights(spec, epi, trans);
   if (!epi && !trans)
      return RenderDarkMovie(spec, onFrame, info, err);
   if (epi && trans)
      return RenderCombinedMovie(spec, onFrame, info, err, progress);
   if (trans && GroundTruthNoPixels())
   {
      // The lamp alone and a host that drops the frames: the ground truth's frame rows, no scene, frames of zeros.
      ScopeSetup S;
      if (!MakeScopeSetup(spec, S, err))
         return false;
      info = ScopeMovieInfo();
      info.width = S.W;
      info.height = S.H;
      info.frames = S.N;
      DriftInfo(S, info);
      const std::vector<uint16_t> zero(static_cast<size_t>(S.W) * S.H, 0);
      for (long f = 0; f < S.N; f++)
      {
         GroundTruthPlainFrame(S, spec, f);
         if (!onFrame(f, zero))
            break;
      }
      return true;
   }
   if (trans)
      return RenderBrightfieldMovie(spec, onFrame, info, err);
   FluorescenceMovie fm;
   return fm.Begin(spec, false, err) && fm.Render(onFrame, info, err, progress);
}

// ---- read-only views for diagnostics (ScopeResolved.h) ----

bool ScopeResolve(const ScopeSpec& spec, ScopeResolved& out, std::string& err)
{
   ScopeSetup S;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   out = ScopeResolved();
   out.W = S.W;
   out.H = S.H;
   out.N = S.N;
   out.seed = S.seed;
   out.expSec = S.expSec;
   out.t0Sec = S.t0Sec;
   const ScopeCamera& c = S.camera;
   ScopeResolvedCamera& o = out.camera;
   o.preset = c.preset;
   o.qeCurve = c.qeCurve;
   o.qeFlat = c.qeFlat;
   o.emccd = c.emccd;
   o.darkPerSec = c.darkPerSec;
   o.gainElectronsPerAdu = c.gainPhotonsPerAdu;
   o.offsetAdu = c.offsetAdu;
   o.offsetStdAdu = c.offsetStdAdu;
   o.readNoiseElectrons = c.readNoiseElectrons;
   o.gainStdFraction = c.gainStdFraction;
   o.readNoiseStdFraction = c.readNoiseStdFraction;
   o.emGain = c.emGain;
   o.cicElectrons = c.cicElectrons;
   o.bitDepth = c.bitDepth;
   out.p = S.p;
   out.lp = S.lp;
   out.labels = S.labels;
   out.cf = S.cf;
   out.q = S.q;
   out.drift = S.drift;
   return true;
}

bool RenderScopePhotons(const ScopeSpec& spec, const ScopePhotonSink& onPhotons, ScopeMovieInfo& info,
                        std::string& err, const ScopeSpec* past, bool carryRunningImages,
                        const ScopeProgress* progress, LightHistory* hostHistory, const LightState* hostLight,
                        bool anchorMeanField, const FluorescenceFrameOptions::HostNoise* hostNoise)
{
   // A past: the sample lit by its light from 0 to start-sec, then by the movie's (a light history of two records
   // over the query; the field stops grown to it), as the adapter's movies read theirs. A host's history instead:
   // as given.
   LightHistory history;
   LightState now;
   if (past && !hostHistory)
   {
      ScopeSetup S;
      LightState before;
      if (!MakeScopeSetup(spec, S, err) || !MakeLightState(*past, true, before, err) ||
          !MakeLightState(spec, true, now, err))
         return false;
      const double g = kMapMarginUm;   // (the box the movie's map spans)
      GrowFieldStop(before, S.q.x0Um - g, S.q.y0Um - g, S.q.x1Um + g, S.q.y1Um + g);
      GrowFieldStop(now, S.q.x0Um - g, S.q.y0Um - g, S.q.x1Um + g, S.q.y1Um + g);
      history.Advance(S.t0Sec, before);
   }
   LightHistory* const hist = hostHistory && hostLight ? hostHistory : past ? &history : nullptr;
   const LightState* const light = hostHistory && hostLight ? hostLight : past ? &now : nullptr;
   const auto noFrames = [](long, const std::vector<uint16_t>&) { return true; };
   bool epi = false, trans = false;
   ScopeLights(spec, epi, trans);
   if (!epi && !trans)
   {
      // RenderDarkMovie without its noise chain: zero photons.
      const auto t0 = std::chrono::steady_clock::now();
      ScopeSetup S;
      if (!MakeScopeSetup(spec, S, err))
         return false;
      info = ScopeMovieInfo();
      info.width = S.W;
      info.height = S.H;
      info.frames = S.N;
      const std::vector<float> zero(static_cast<size_t>(S.W) * S.H, 0.0f);
      for (long f = 0; f < S.N; f++)
      {
         GroundTruthPlainFrame(S, spec, f);
         if (!onPhotons(f, zero))
            break;
      }
      info.totalSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      return true;
   }
   const bool noPixels = GroundTruthNoPixels();   // (the lamp's light is in no ground-truth column)
   if (epi && trans && !noPixels)
   {
      // RenderCombinedMovie up to its noise chain.
      FluorescenceMovie fm;
      fm.CarryRunningImages(carryRunningImages);
      fm.AnchorMeanField(anchorMeanField);
      ScopeSetup S;
      BrightfieldSpec bs;
      if (!fm.Begin(spec, false, err, carryRunningImages ? DefaultLiveWidefieldAccel() : nullptr, hist, light) ||
          !MakeScopeSetup(spec, S, err) ||
          !ScopeBrightfieldSpec(spec, bs, err))
         return false;
      MovieCache& cache = SharedMovieCache();
      BrightfieldPhotons lamp;
      // (a live host: the lamp's scene anchored under drift, its focus images kept -- LiveLamp)
      if (carryRunningImages ? !lamp.BeginLive(spec, S, cache, anchorMeanField, err)
                             : !(cache.brightfield.Update(cache.source, bs, cache.version, err) &&
                                 lamp.Begin(spec, S, cache.brightfield, err)))
         return false;
      const double qeLamp = SampleAt(S.lp.qe, ScopeSpecGet(spec, "bf-wavelength-nm"));
      std::vector<float> sum;
      FluorescenceFrameOptions opt;
      opt.onPhotons = [&](long f, const std::vector<float>& fl) {
         const std::vector<float>& bf = lamp.At(cache.brightfield, S, f);
         sum.resize(fl.size());
         for (size_t i = 0; i < fl.size(); ++i)
            sum[i] = fl[i] + static_cast<float>(bf[i] * qeLamp);
         return onPhotons(f, sum);
      };
      return fm.Render(noFrames, info, err, progress, &opt);
   }
   if (trans && !epi)
   {
      // RenderBrightfieldMovie / BrightfieldFrames up to the noise chain: the lamp's photons per frame.
      const auto t0 = std::chrono::steady_clock::now();
      ScopeSetup S;
      if (!MakeScopeSetup(spec, S, err))
         return false;
      if (noPixels)
      {
         // A host that drops the frames: the ground truth's frame rows, no scene, zero photons.
         info = ScopeMovieInfo();
         info.width = S.W;
         info.height = S.H;
         info.frames = S.N;
         DriftInfo(S, info);
         const std::vector<float> zero(static_cast<size_t>(S.W) * S.H, 0.0f);
         for (long f = 0; f < S.N; f++)
         {
            GroundTruthPlainFrame(S, spec, f);
            if (!onPhotons(f, zero))
               break;
         }
         info.totalSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
         return true;
      }
      MovieCache& cache = SharedMovieCache();
      std::lock_guard<std::mutex> lock(cache.mutex);
      if (!ConfigureShared(cache, S.cf, err))
         return false;
      BrightfieldSpec bs;
      BrightfieldPhotons lamp;
      if (carryRunningImages ? !lamp.BeginLive(spec, S, cache, anchorMeanField, err)
                             : !(ScopeBrightfieldSpec(spec, bs, err) &&
                                 cache.brightfield.Update(cache.source, bs, cache.version, err) &&
                                 lamp.Begin(spec, S, cache.brightfield, err)))
         return false;
      info = ScopeMovieInfo();
      info.width = S.W;
      info.height = S.H;
      info.frames = S.N;
      info.querySec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      DriftInfo(S, info);
      for (long f = 0; f < S.N; f++)
      {
         GroundTruthPlainFrame(S, spec, f);
         if (!onPhotons(f, lamp.At(cache.brightfield, S, f)))
            break;
      }
      info.totalSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      return true;
   }
   FluorescenceMovie fm;
   fm.CarryRunningImages(carryRunningImages);
   fm.AnchorMeanField(anchorMeanField);   // (a live host under drift: a pose that moves every frame)
   FluorescenceFrameOptions opt;
   opt.onPhotons = onPhotons;
   if (hostNoise)
      opt.hostNoise = *hostNoise;   // (the lasers alone: the GPU may splat the blinks and add the host's noise)
   // (a live host: the mean-field scenes' convolutions on the GPU where one is installed)
   return fm.Begin(spec, false, err, carryRunningImages ? DefaultLiveWidefieldAccel() : nullptr, hist, light) &&
          fm.Render(noFrames, info, err, progress, &opt);
}

// ---- a movie in strips (ScopeMovie.h) ----

unsigned ScopeStripMarginPx(const ScopeSpec& spec)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   const double um = std::max(1e-3, O("pixel-nm") / 1000.0);
   // The farthest a light reaches into a strip from outside it: a blink's or a per-dye splat's kernel, the mean
   // field's kernel, the 500 nm core box of the ground truth; plus the drift's xy range.
   double reach = std::max(O("psf-kernel-half-width-nm") / 1000.0, O("wf-kernel-um")) + 0.5;
   ScopeSetup S;
   std::string err;
   if (MakeScopeSetup(spec, S, err) && S.driftOn)
      reach += S.driftRange.MaxXyNm() / 1000.0;
   return static_cast<unsigned>(std::ceil(reach / um)) + 2;
}

namespace {
// The strips' memory budget: the host's, else MemoryBudgetBytes (in WebAssembly 2.5 GB of the module's 4 GB heap).
double StripBudgetBytes(double budgetBytes)
{
   double budget = budgetBytes > 0 ? budgetBytes : MemoryBudgetBytes();
#if defined(__EMSCRIPTEN__)
   if (!(budget > 0))
      budget = 2.5 * 1073741824.0;   // (the viewer module's heap is 4 GB; the browser's rest)
#endif
   return budget;
}
// The share of it a strip's dyes may hold (2026-11-23): the core lets the blocks a query has finished with go past
// that many dyes (SampleSource::SetDyeHardCap, core ABI 21), so a strip's dyes are walked through, not held whole (a
// strip of a dense 1600 px field held ~3 GB of dyes, one of a 5000 px field ~8 GB).
constexpr double kStripDyeShare = 0.2;
double StripDyeHardCap(double budget)
{
   return budget > 0 ? std::max(4e6, kStripDyeShare * budget / kEstBlinkDyeBytes) : 1e15;
}
} // namespace

unsigned ScopeStripRows(const ScopeSpec& spec, int framesInFlight, double budgetBytes)
{
   unsigned W = 0, H = 0;
   ScopeSpec whole = spec;
   whole.erase("window-y0");
   whole["window-rows"] = 1;   // (the strips' sensor cap)
   ScopeSensorDims(whole, W, H);
   whole.erase("window-rows");
   const double budget = StripBudgetBytes(budgetBytes);
   const unsigned m = ScopeStripMarginPx(whole), least = std::min(H, std::max(64u, 4 * m));
   if (!(budget > 0))
      return H;
   // A strip's dyes are held up to the hard cap's (RenderScopeMovieStrips), the rest walked through.
   const double dyeCapBytes = StripDyeHardCap(budget) * kEstBlinkDyeBytes;
   for (unsigned rows = H;; rows = (rows + 1) / 2)
   {
      if (rows <= least)
         return least;
      ScopeSpec w = whole;
      w["window-y0"] = 0;
      w["window-rows"] = std::min(H, rows + 2 * m);
      ScopeMemoryEstimate est;
      std::string err;
      if (EstimateScopeMemory(w, framesInFlight, est, err, true) &&
          est.Total() - est.dyeBytes + std::min(est.dyeBytes, dyeCapBytes) <= budget)
         return rows;
   }
}

bool ScopeNeedsStrips(const ScopeSpec& spec, int framesInFlight, double budgetBytes)
{
   ScopeSpec whole = spec;
   whole.erase("window-y0");
   whole["window-rows"] = 1;
   unsigned W = 0, H = 0;
   ScopeSensorDims(whole, W, H);
   if (W > kMaxFovPx || H > kMaxFovPx)
      return true;
   whole.erase("window-rows");
   return ScopeStripRows(whole, framesInFlight, budgetBytes) < H;
}

bool RenderScopeMovieStrips(const ScopeSpec& spec, unsigned stripRows, const ScopeRows& onRows, ScopeMovieInfo& info,
                            std::string& err, const ScopeProgress* progress)
{
   if (ScopeSpecGet(spec, "window-rows") > 0)
   {
      err = "a movie in strips makes its own windows (window-rows is set)";
      return false;
   }
   ScopeSpec whole = spec;
   whole["window-rows"] = 1;   // (the strips' sensor cap: kMaxStripFovPx)
   unsigned W = 0, H = 0;
   ScopeSensorDims(whole, W, H);
   whole.erase("window-rows");
   const unsigned rows = stripRows > 0 ? std::min(stripRows, H) : ScopeStripRows(whole, 32);
   const unsigned m = ScopeStripMarginPx(whole);
   // The strips' dyes walked through past the hard cap (StripDyeHardCap), the cap lifted after.
   struct HardCap
   {
      explicit HardCap(double dyes) { Set(dyes); }
      ~HardCap() { Set(1e15); }
      static void Set(double dyes)
      {
         MovieCache& cache = SharedMovieCache();
         std::lock_guard<std::mutex> lock(cache.mutex);
         cache.source.SetDyeHardCap(dyes);
      }
   } hardCap(StripDyeHardCap(StripBudgetBytes(0)));
   const unsigned strips = (H + rows - 1) / rows;
   GroundTruth* const gt = ActiveGroundTruth();
   const long gtBase = gt ? gt->frameBase : 0;
   const size_t gtFrom = gt ? gt->emitters.size() : 0;
   const GroundTruth::Window gtWas = gt ? gt->window : GroundTruth::Window();
   const auto t0 = std::chrono::steady_clock::now();
   bool ok = true, stopped = false;
   for (unsigned s = 0; s < strips && ok && !stopped; ++s)
   {
      const unsigned y0 = s * rows, y1 = std::min(H, y0 + rows);
      const unsigned wy0 = y0 > m ? y0 - m : 0, wy1 = std::min(H, y1 + m);
      ScopeSpec w = spec;
      w["window-y0"] = wy0;
      w["window-rows"] = wy1 - wy0;
      if (gt)
      {
         gt->frameBase = gtBase;   // (every strip's frames are the movie's)
         gt->window.on = true;
         gt->window.frames = s == 0;
         gt->window.rowY0 = wy0;
         gt->window.ownY0 = s == 0 ? -std::numeric_limits<double>::infinity() : static_cast<double>(y0 - wy0);
         gt->window.ownY1 = s + 1 == strips ? std::numeric_limits<double>::infinity() : static_cast<double>(y1 - wy0);
      }
      ScopeProgress stripProgress;
      if (progress)
         stripProgress = [&](const char* stage, double frac, const std::string& detail) {
            (*progress)(stage, (s + std::max(0.0, std::min(1.0, frac))) / strips, detail);
         };
      ScopeMovieInfo si;
      const unsigned skip = y0 - wy0, n = y1 - y0;
      ok = RenderScopeMovie(
         w,
         [&](long f, const std::vector<uint16_t>& adu) {
            if (s == 0 && f == 0)
            {
               info = si;   // (the description, before the first rows: a host writes it with them)
               info.height = H;
            }
            if (!onRows(f, y0, n, adu.data() + static_cast<size_t>(skip) * W))
            {
               stopped = true;
               return false;
            }
            return true;
         },
         si, err, progress ? &stripProgress : nullptr);
      if (s == 0)
         info = si;
      else
         info.blinks += si.blinks;
      // The world's dye cache emptied before the next strip (2026-11-20): it kept this strip's dyes while the next
      // one's were made (the viewer's heap 2.0 -> 2.8 -> 3.0 GB over the first strips at 1600 px, then out of memory in a
      // 1000-frame Record). The margin rows' blocks are made again.
      if (ok && !stopped && s + 1 < strips)
      {
         MovieCache& cache = SharedMovieCache();
         std::lock_guard<std::mutex> lock(cache.mutex);
         cache.source.TrimDyeCache(ScopeSpecGet(spec, "x"), ScopeSpecGet(spec, "y"));
      }
   }
   if (gt)
   {
      gt->window = gtWas;
      gt->frameBase = gtBase + info.frames;
      // frame-major (each strip's rows in frame order, the strips in order within a frame)
      std::stable_sort(gt->emitters.begin() + static_cast<std::ptrdiff_t>(gtFrom), gt->emitters.end(),
                       [](const GroundTruth::Emitter& a, const GroundTruth::Emitter& b) { return a.frame < b.frame; });
   }
   info.height = H;
   info.totalSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
   return ok;
}

} // namespace sim
