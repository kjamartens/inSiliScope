// SPDX-License-Identifier: BSD-3-Clause
// The engine's options: the table (name, default, help, the settings file's part, an enumeration's names), a
// spec's values read, set and parsed, the specimen's and the beads' parameters, the camera's field.
// (Was in ScopeMovie.cpp; a file of the orchestrator since 2026-12-10.)
#include "scope/ScopeMovie.h"
#include "scope/ScopeInternal.h"

#include "catalog/Catalog.h"
#include "catalog/SlideDyes.h"
#include "imaging/ZernikeModes.h"
#include "lightfield/Excitation.h"
#include "lightfield/SimPattern.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace sim {

namespace {

// The default 640 nm intensity, the DNA-PAINT presets' 1 kW/cm^2 (estimate; was
// 0.1607 until 2026-10-05, what gave ATTO 655 the single-dye default's 6375
// photoelectrons/s while ON; scope_movie.js DEFAULT_LASER_640_KW, issue 16).
constexpr double kDefaultLaser640KW = 1.0;

} // namespace

// The structures' option prefixes: the targets of data/specimens.json (JS world.js STRUCTURES), index = ISC_STRUCT_*.
const char* StructurePrefix(int s)
{
   return TargetAt(s).prefix;
}

namespace {

// The texts of a target's label options (JS scope_movie.js TARGET_TEXT; a new target adds its entry).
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

} // namespace

const TargetText& TextOf(const TargetData& t)
{
   for (const TargetText& x : kTargetText)
      if (!std::strcmp(x.id, t.id))
         return x;
   throw std::runtime_error(std::string("ScopeMovie.cpp: no option texts for target '") + t.id + "' (kTargetText)");
}

namespace {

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

} // namespace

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

} // namespace sim
