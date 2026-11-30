///////////////////////////////////////////////////////////////////////////////
// FILE:          ScopeMovie.h
// PROJECT:       insiliscope
// SUBSYSTEM:     Simulation engine (no MMDevice dependency)
//-----------------------------------------------------------------------------
// DESCRIPTION:   A short cell-field movie without Micro-Manager, for one FOV:
//                the cli's and the viewer's engine (issue 16). Fluorescence
//                (modality 0): every structure's label in its mode
//                (dSTORM, PALM, DNA-PAINT, WideField) through the light path
//                (DyeLibrary.h, LightPath.h): blinks per (structure, state)
//                group with that group's PSF kernel (one per detected
//                wavelength, rounded to 2 nm), continuous populations
//                (WideField dyes, PALM pre states, the dSTORM initial ON)
//                mean-field (WidefieldRender.h) or per dye (a running
//                image), the DNA-PAINT free imager as a static offset, then
//                ApplyNoiseChain at QE 1. BrightField (modality 1):
//                BrightfieldRender.h. Used by cli/ (TIFF files) and the
//                viewer (web/, via the WASM export isc_scope_movie). PSF:
//                GibsonLanniZernike (C++ ZernikePsf.h; psf-* options = the
//                PSFParam_ properties) or Gaussian (psf-model 0);
//                RichardsWolf/GibsonLanni need the adapter's JVM.
//
// LICENSE:       BSD-3-Clause (see LICENSE at the repository root)

#pragma once

#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace sim {

struct ScopeOption
{
   const char* name;
   double value;       // default
   const char* help;
};

// Every named option with its default (the adapter's property defaults).
const std::vector<ScopeOption>& ScopeMovieOptions();

// Option values by name; missing ones take their default. Besides the named
// options, "p.<name>" passes a core world parameter through (the prototype's
// names, e.g. p.mtWobbleTurn); unknown p.* names are ignored. "zern.<j>"
// (j = 0..27) sets Zernike coefficient j in waves, replacing the preset's.
// "<prefix>-dye.<field>" (prefix mt) and "dye<N>.<field>" override a field
// of a structure's dye or of slot N (DyeFieldNames()).
// The text options (2026-11-19, ScopeTextOptions: bfp-maps, the BFP light maps' equations) ride beside the numbers in
// `text`: a copy of a spec keeps them; a spec's text is "name=\"...\"" (ParseScopeSpec, ScopeSpecText).
struct ScopeSpec : std::map<std::string, double>
{
   using std::map<std::string, double>::map;
   ScopeSpec() = default;
   std::map<std::string, std::string> text;
};

// False for a name that is neither a named option nor p.* / zern.*.
bool ScopeSpecSet(ScopeSpec& spec, const std::string& name, double value);
double ScopeSpecGet(const ScopeSpec& spec, const char* name);
// The text options: name, default, help (and their part, ScopeOptionPart). False for a name that is not one.
struct ScopeTextOption
{
   const char* name;
   const char* value;   // default
   const char* help;
};
const std::vector<ScopeTextOption>& ScopeTextOptions();
bool IsScopeTextOption(const std::string& name);
bool ScopeSpecSetText(ScopeSpec& spec, const std::string& name, const std::string& value);
std::string ScopeSpecGetText(const ScopeSpec& spec, const char* name);
// A text value quoted for a spec's text ("..." with \" and \ escaped; newlines as the two characters \n).
std::string ScopeQuoteText(const std::string& v);
// The mounted specimen (the spec's 'specimen': its index in data/specimens.json; JS scopeSpecimen), its targets'
// structure ids (ISC_STRUCT_*; only those labels render; JS mountedStructures) and the world's specimen params
// (core params specimen + origami*: the origami-* options, p.<name> on top; JS scopeSpecimenParams).
int ScopeSpecimen(const ScopeSpec& spec);
std::vector<int> ScopeMountedStructures(const ScopeSpec& spec);
// The test specimen's chrome: each TetraSpeck component's equivalent dyes per um^2 of chrome surface (solved once so a
// large in-focus chrome area reaches full scale at 1.1 kW/cm^2 under each Slide-* preset; spec/ALGORITHM.md "Test
// specimen"). Empty on a failure.
std::vector<std::pair<std::string, double>> ScopeTestTargetDensities();
std::vector<std::pair<std::string, double>> ScopeSpecimenParams(const ScopeSpec& spec);
// The world's fiducial params (core params fid*): the fid-* options (fid-diameter-nm -1 = the type's size), then
// p.<name> on top (JS scopeFiducialParams; the core clamps them).
std::vector<std::pair<std::string, double>> ScopeFiducialParams(const ScopeSpec& spec);
// The fid-height names (Coverslip, OnTop, Layer).
const std::vector<std::string>& ScopeFiducialHeightNames();
// The DNA-origami design ids (data/origami/designs.json; option origami-design = the index).
std::vector<std::string> ScopeOrigamiDesignIds();
// The focus when the spec gives no z (ScopeSpecGet(spec, "z") returns it): 0.5 um for the cell field, the docking
// strands' height for the nanorulers (JS scopeDefaultZ).
double ScopeDefaultZ(const ScopeSpec& spec);
// An option's value from text: a number, or a name (modality: Fluorescence,
// BrightField; psf-model: Gaussian, GibsonLanniZernike, ...; psf-mask: None,
// DoubleHelix; psf-interp: Nearest, Linear, Cubic, Fft; psf-zernike-preset:
// the PSFParam_PsfZernikePreset names; mt-dye, mt-mode, dye<N>.source,
// dichroic, em-filter, light-preset, camera-preset, qe-curve, camera-type:
// their data/dyes ids). False if neither.
bool ScopeOptionValue(const std::string& name, const char* text, double& value);
// The names an option's value may be given by (ScopeOptionValue: name i = value i), or nullptr for a numeric option.
const std::vector<std::string>* ScopeOptionNames(const std::string& name);
// The part of a settings file (docs/dev/SAVE_SETTINGS.md) an option belongs to: "instrument" (the hardware),
// "settings" (how it is driven, and the render quality), "sample", "measurement" (where and how long it is imaged), or
// "host" (how this run works, not what it shows: disk-cache, prepare; never saved); nullptr for a name that is not an
// option. Named options, p.* (sample), zern.* (instrument) and the dye field overrides (sample).
const char* ScopeOptionPart(const std::string& name);
// "k=v k=v ..." (spaces, commas or semicolons; a text option k="..." with \" \\ \n escapes); false (with err) on
// a bad token.
bool ParseScopeSpec(const std::string& text, ScopeSpec& spec, std::string& err);

struct ScopeMovieInfo
{
   unsigned width = 0, height = 0;
   long frames = 0;
   size_t blinks = 0;
   long dyes = 0;            // dyes of the continuous populations in the z range
   double halfTimeSec = 0;   // unused since issue 16 (infinity)
   double querySec = 0, totalSec = 0;
   std::string description;   // one line of the settings, for file metadata
   std::vector<double> driftNm; // sample drift: x, y, z per frame (empty: none)
   // A structured pattern: per frame its angle index, phase index and rotation (degrees), 3 per frame (empty: none).
   std::vector<double> patternStates;
};

struct PsfGeneratorRequest;
struct PsfKernelCache;
// The spec's PSF at an emission wavelength as the camera's
// BuildPsfGeneratorRequest would build it from the same PSFParam_ values.
// False for psf-model 0 (Gaussian; err empty) or a bad value (err set).
bool ScopePsfRequest(const ScopeSpec& spec, double wavelengthNm, PsfGeneratorRequest& req, std::string& err);
// The pupil's 28 Zernike coefficients (OSA 0-27, waves): the psf-zernike-preset's, each zern.<j> in the spec replacing
// its own (= Objective.ZernikeCoefficients after a preset and edits).
bool ScopeZernike(const ScopeSpec& spec, std::vector<double>& z, std::string& err);
// Its kernel (memoized, ComputePsfKernelCache); cache.valid = false and true
// returned for the Gaussian.
bool ScopePsfKernel(const ScopeSpec& spec, double wavelengthNm, PsfKernelCache& cache, std::string& err);
// Hosts with the PSFGenerator JVM (the adapter) build psf-model 1/2
// (RichardsWolf, GibsonLanni) requests themselves: the hook gets the spec and
// the wavelength and fills req (false: an error). Unset: those models are
// rejected.
using ScopePsfHook = std::function<bool(const ScopeSpec& spec, double wavelengthNm, PsfGeneratorRequest& req)>;
void SetScopePsfRequestHook(ScopePsfHook hook);

// The detection of structure s's dye state (pre: the PALM pre state) in the
// spec's light path: detected fraction, PSF wavelength (nm), detected photons
// per second while emitting, and the ON time now (dSTORM: scaled by the
// excitation). False (with err) on a bad spec; emits = false for a dark state.
struct ScopeStateReadout
{
   bool emits = false;
   double detectedFraction = 0, lambdaNm = 0, detectedPerSec = 0, onSecNow = 0;
};
bool ScopeLabelState(const ScopeSpec& spec, int structure, bool pre, ScopeStateReadout& out, std::string& err);

// Structure s's effective dye and mode as the spec gives them (JS scopeStructureDye): <prefix>-mode -2 (Global) takes
// the mode option, <prefix>-dye -1 (Typical) the target's typical dye in that mode (data/dyes/library.json
// typicalLabels); choice: the resolved index into DyeChoices(). And its labelled % (-1: the target's typical % in mode).
struct EffectiveDye;
bool ScopeStructureDye(const ScopeSpec& spec, int s, EffectiveDye& eff, int& choice, std::string& err);
double ScopeStructureLabelingPct(const ScopeSpec& spec, int s, int mode);
// Whether target s is mounted, labelled and present (JS scopeTargetOn): its specimen is mounted, its dye is not None,
// its labelled % is not 0 and its geometry exists (<prefix>-density > 0 where that option exists: mt-density,
// npc-density). An off target has no dyes, no PSF group, no imager background; the auto light preset leaves it out.
bool ScopeTargetOn(const ScopeSpec& spec, int s);
// A target's Micro-Manager row prefix (<Device>.<Row>_*: Microtubules, NuclearPores, Docking).
const char* ScopeTargetRow(int s);
// A light preset's values: a library preset's, or the auto preset's combination (lasers per LaserLines(), kW/cm^2).
struct ScopeLightPresetValues
{
   std::string id, excitationFilter, dichroic, emissionFilter;
   std::vector<double> lasers;
   double bfpPosition = 0;   // the illumination geometry it sets (ScopePresetBfpPosition)
};
// The auto light preset of a spec (JS autoLightPreset; light-preset 0): the presets of the labelled targets' dyes in
// their modes combined, whatever the spec's light-preset option says.
bool ScopeAutoLightPreset(const ScopeSpec& spec, ScopeLightPresetValues& out, std::string& err);
// The state a movie's PSF preview uses (JS scopePsfPreview): the first labelled target's main state, else its PALM pre
// state; emits = false (the caller takes 670 nm) when no target emits.
bool ScopePreviewState(const ScopeSpec& spec, ScopeStateReadout& out, std::string& err);

// A PSF wavelength rounded to 2 nm (< 0.3 % in PSF width), so small light-path
// or dye changes reuse a kernel (JS kernelWavelengthNm).
double KernelWavelengthNm(double lambdaNm);

// The PSF a movie of the spec uses, for display (the viewer's Preview PSF): the
// first labelled target's emitting state's kernel (KernelWavelengthNm of its detected
// wavelength; the pre state when the main one is dark) and, per z plane, the
// camera image (camSize^2) of one emitter of 1 photon at the centre of the
// middle pixel, splatted as a movie does (PlanSplat/SplatRows with the spec's
// interpolation). Gaussian (psf-model 0): one plane, the Gaussian sampled at
// psf-oversampling, and its RenderGaussianPSF image. JS scopePsfPreview.
struct ScopePsfPreview
{
   bool gaussian = false;
   int oversampling = 1, size = 0, nz = 0, camSize = 0;
   double zStepNm = 0, lambdaNm = 0;
   std::vector<float> planes, cams;   // nz * size^2 (sum 1 each), nz * camSize^2
};
bool MakeScopePsfPreview(const ScopeSpec& spec, ScopePsfPreview& out, std::string& err);

// The cell geometry of the spec's world (the same world the movie renders)
// in the square of side sizeUm centred on the spec's x, y, as JSON in world
// um: {"x0","y0","x1","y1","cells":[{"x","y","height","outline":[[x,y]...],
// "nucleus":{"x","y","rot","long","short","z","height"}, with detail also
// "mesh":{"rings","n","v":[[x,y,h]...]}, "mts":[[[x,y,z]...]...]}]}. The
// cell-local geometry is rotated by packRot and moved to the cell's x, y
// (the viewer's localToWorld). Image row 0 of a movie is the smallest y.
// ABI 12: also "specimen" and "origami":[{"tx","ty","i","design","x","y",
// "yaw","roll","endAngle","fold","outline":[[x,y]...], with detail also
// "sites":[[k,n,x,y,z,restX,restY,restH,bentX,bentY,fluorescent]...]}] (a
// nanoruler world's molecules; none in a cell field, which has no cells then).
// ABI 13: with detail each cell also has "npcs":[[x,y,z,nx,ny,nz,e1x,e1y,e1z]...]
// (isc_cell_npcs in world um: centre, outward normal, ring direction e1).
bool ScopeGeometryJson(const ScopeSpec& spec, double sizeUm, bool detail, std::string& json, std::string& err);

// The largest FOV side, pixels (the spec's size and height).
constexpr double kMaxFovPx = 4096;
// The largest sensor side of a movie rendered in strips (a window, window-rows > 0: docs/dev/LARGE_RECORDS.md).
constexpr double kMaxStripFovPx = 16384;

// Frame size and count of a spec (no rendering): w = size, h = height (0: = size), each 1..kMaxFovPx; with a window
// (window-rows > 0) h is the window's rows.
void ScopeMovieDims(const ScopeSpec& spec, unsigned& w, unsigned& h, long& frames);
// The whole sensor (2026-11-20): w = size, h = height (0: = size), each 1..kMaxFovPx (kMaxStripFovPx with a window).
void ScopeSensorDims(const ScopeSpec& spec, unsigned& w, unsigned& h);
// A window of the sensor (window-y0, window-rows; docs/dev/LARGE_RECORDS.md): its first row and rows, within the
// sensor; none: 0 and the sensor's height. A window renders those rows as a camera of its own, with everything
// defined over the field (the beam, the background's grid, the beads, the regime switches, the camera's maps) the
// whole sensor's, so the windows of a sensor together give its movie.
void ScopeWindowRows(const ScopeSpec& spec, unsigned& y0, unsigned& rows);

// What a render of the spec would hold in memory at its peak, bytes (2026-11-18), estimated before it runs: the
// labelled dyes in the field (counted in sample windows of the world, scaled to the field: the core generates every
// one), the PSF kernels, the images in flight and the BrightField / WideField grids. Calibrated against measured peaks
// (spec/ALGORITHM.md "Memory estimate"); on the high side by design. framesInFlight: frames rendered at once (the
// adapter's render-ahead K, a movie's batch).
struct ScopeMemoryEstimate
{
   unsigned w = 0, h = 0;
   double fieldUm2 = 0;    // the dyes' query rect (the FOV and its PSF margin)
   double dyes = 0;        // labelled dyes in it, all structures
   double events = 0;      // the movie's blinks (movieEvents)
   double baseBytes = 0, kernelBytes = 0, dyeBytes = 0, imageBytes = 0, sceneBytes = 0, eventBytes = 0;
   double Total() const { return baseBytes + kernelBytes + dyeBytes + imageBytes + sceneBytes + eventBytes; }
};
// movieEvents (2026-11-20; the strip height, ScopeStripRows): also the blinks of the whole movie (spec frames), which a
// movie holds from its start (a 1000-frame DNA-PAINT Record of a 1600 px field: ~1.4 GB); without it a live frame's
// (the adapter's check, a frame at a time).
bool EstimateScopeMemory(const ScopeSpec& spec, int framesInFlight, ScopeMemoryEstimate& out, std::string& err,
                         bool movieEvents = false);

// "" when the spec's estimate fits this machine's budget (MemoryBudget.h; or no budget is known), else a sentence for
// the user: the estimate and its largest parts, the RAM, the largest square FOV that would fit. A spec the estimate
// cannot read gives "" (the render reports its own error).
std::string ScopeMemoryRefusal(const ScopeSpec& spec, int framesInFlight);
// A live view's spare time: the mean-field scenes' dye tiles within marginUm of the spec's FOV made ahead, while
// budgetMs lasts. True when none is missing.
bool PrefetchScopeTiles(const ScopeSpec& spec, double marginUm, double budgetMs);

// Progress of a movie, per frame: ("frames", fraction done, a JSON object
// {"frame","frames","blinks","backends":[...]} naming which backend drew each
// part of the frame: the SMLM splat, mean-field (FFT) or per dye).
using ScopeProgress = std::function<void(const char* stage, double frac, const std::string& detailJson)>;

class WidefieldScene;

// A fluorescence movie in steps: Begin (the world, the groups' kernels, the
// blinks, the continuous populations and the mean-field scenes of those that
// start mean-field), then -- in GPU mode, images deferred -- each mean-field
// scene's images from a GPU host (MeanFieldScene(i).MakeGpuJob,
// SetMeanFieldImages: the viewer's WebGPU) or ComputeCpuImages(), then Render
// (background, blinks, continuous populations, noise per frame).
// RenderScopeMovie runs the steps on the CPU. Begin holds the movie cache's
// lock until the object is destroyed.
class WidefieldAccelerator;
struct PsfKernelCache;
struct BlinkEvent;

// What a host (the Micro-Manager adapter) adds per frame on top of the JS
// reference's movie, all off by default (= the JS): the focal plane per frame
// (a z sequence), a drift of the blinks (px), the illumination field (W x H,
// peak 1: multiplies the background, the imager offset and each blink at its
// site) and a background fade factor. Continuous populations are neither
// drifted nor shaped by the field.
struct FluorescenceFrameOptions
{
   std::function<double(long f)> zStageUm;              // empty: the spec's z
   std::function<void(long f, double& dxPx, double& dyPx)> driftPx;
   const std::vector<float>* illumField = nullptr;
   std::function<double(long f)> backgroundScale;       // empty: 1
   // Set: the photon images (before the camera) go here instead of the noise
   // chain and onFrame (the host adds its own noise).
   std::function<bool(long f, const std::vector<float>& photons)> onPhotons;
   // With onPhotons: the images hold the continuous populations only (no
   // background, no splatted blinks; the binned and mean-field frames' blinks
   // are in) -- a host that splats the blinks itself (the adapter's GPU,
   // FluorescenceSimplePlan, FluorescenceSimpleGroup::splatFrame) adds the rest.
   bool populationsOnly = false;
   // With onPhotons: the host's own camera noise, for the frames whose blinks the GPU splats (the viewer's WebGPU,
   // SetDefaultBlinkSplatGpu; 2026-11-29, live frames): the GPU's noise stream is keyed (seed, frame0 + f), on the
   // movie's camera maps (NoiseSetup: the maps a live host makes from the same seed), and such a frame goes to onAdu
   // as ADU instead of onPhotons. A frame without GPU blinks, and every frame without a GPU host, goes to onPhotons
   // as before. Unset onAdu: off.
   struct HostNoise
   {
      uint32_t seed = 0, frame0 = 0;
      std::function<bool(long f, const std::vector<uint16_t>& adu)> onAdu;
   };
   HostNoise hostNoise;
};

// The inputs a dye's rates depend on (ScopeKineticEnv): the options of the
// lasers, excitation filter, dichroic, the imager concentrations, and the
// dyes with their modes and overrides. An epoch of the adapter's
// illumination history.
using KineticEnv = ScopeSpec;
KineticEnv ScopeKineticEnv(const ScopeSpec& spec);
// The excitation a spec's light path brings to the sample (every laser line
// through the excitation filter and the dichroic), kW/cm^2; 0 (or a bad
// spec): it lights nothing.
double ScopeSampleIntensityKwCm2(const ScopeSpec& spec);
// The light history's inputs (LightHistory.h). The laser lines reaching the sample: each line's kW/cm^2 through the
// excitation filter x the dichroic's reflectance at it, lines at 0 left out; false (err) on a bad spec.
struct LaserLine;
bool ScopeSampleLines(const ScopeSpec& spec, std::vector<LaserLine>& lines, std::string& err);
// The labels a movie lit by a past env makes under the current spec (the env's light keys, and its dye keys while
// every structure's dye and mode are the current ones; a dye or mode changed since: the current dye under the past
// light): the rates that past ran at. env = ScopeKineticEnv(cur): the movie's own labels.
struct LabelPhysics;
bool ScopeEnvLabels(const ScopeSpec& cur, const KineticEnv& env, std::vector<LabelPhysics>& labels, std::string& err);

// The BFP position a spec asks for (JS scopeBfpPosition): illum-bfp, else the light preset's bfpPosition (DNA-PAINT:
// HILO) with the mounted specimen's in its place when it has one (the nanorulers: TIRF); 0 (epi) otherwise.
double ScopeBfpPosition(const ScopeSpec& spec);
// The BFP position a light preset sets: its bfpPosition (NaN: none, epi 0) with the mounted specimen's in its place when
// the preset has one (a host applying a preset by name: Lasers.Preset).
double ScopePresetBfpPosition(const ScopeSpec& spec, double presetBfp);
// The excitation geometry of a spec (JS scopeExcitation; Excitation.h): the beam profile over the FOV, the BFP
// position, the objective and the medium; the HILO sheet pivots at the focal plane (focus-um + z).
struct ExcitationSpec;
ExcitationSpec ScopeExcitationSpec(const ScopeSpec& spec);
// The CSLM pinhole's radius in the sample for light of lambdaNm, um: half of cslm-pinhole-au x 1.22 lambda / NA; 0 without
// one (cslm-pinhole-au 0 or not CSLM; spec/ALGORITHM.md "CSLM pinhole").
double ScopePinholeRadiusUm(const ScopeSpec& spec, double lambdaNm);
// Its re-scan magnification M (cslm-rescan, 0.25..5): 1 without a pinhole. pixel-nm is the sample's pixel: a host that
// works it out from the optics divides by M (MM SceneState::PixelSizeNm, the viewer's setPixelSize).
double ScopeRescan(const ScopeSpec& spec);
// The beams of a spec (SimPattern.h; spec/ALGORITHM.md "Structured illumination"): sim-type's beams at illum-bfp,
// polarized per sim-polarization, with the program (sim-phases, sim-angles, sim-order, sim-angle0-deg, sim-phase0, the
// phase drift, the phase matrix sim-pair-phase.<s>.<k>) and the matrix's rows (beam.<j>.<column>) over them; empty beams =
// the legacy single beam.
struct BeamSet;
BeamSet ScopeBeamSet(const ScopeSpec& spec);
// The part of a beam set the kinetics' light depends on (the cycle mean: beams, polarization, angles), for a light
// history's chapter key; empty for the legacy beam.
std::string ScopeBeamMeanKey(const ExcitationSpec& e);
// "beam.<j>.<column>" keys (SimPattern.h BeamColumnNames): j, and the column; -1 for another name.
int BeamKeyIndex(const std::string& name, int* column);
// "sim-pair-phase.<s>.<k>" keys (the phase matrix, Lasers.PatternPhaseMatrix: the phase difference in degrees between
// opposing pair k's beams at state s = angle x phases + phase; SimPattern.h OpposingPairs): s, and k; -1 for another
// name.
int PhaseKeyIndex(const std::string& name, int* pair);
// A host's view of a spec's excitation (the adapter's illumination history and readouts): the geometry and the line
// shares of the first mounted label's main state (empty when no label emits); lightKinetics (optional): whether a
// mounted label's kinetics follow the light (any mode but DNA-PAINT, whose binding needs none). False (err) when the
// spec is bad.
class Excitation;
struct ExcitationLine;
bool ScopeExcitation(const ScopeSpec& spec, Excitation& out, std::vector<ExcitationLine>& shares, std::string& err,
                     bool* lightKinetics = nullptr);
// The shaped background maps (FluorescenceMovie::Begin): made at foci on a kBackgroundFocusStepUm grid and blended
// between the two around the focus, the grid's maps kept in a small cache. A host that moves the focus a lot (the MM
// adapter's live mode) turns the prefetch on: a worker thread then also makes the grid's neighbouring maps (native
// builds; the WASM viewer has no threads). Hosts that unload call BackgroundMapPrefetchShutdown (it joins the worker).
constexpr double kBackgroundFocusStepUm = 0.25;
// FluorescenceMovie::AnchorMeanField: how far the FOV may move from a mean-field scene's anchor (um; the scene's
// margin is 2 um).
constexpr double kMeanFieldAnchorUm = 1.0;
void SetBackgroundMapPrefetch(bool on);
void BackgroundMapPrefetchShutdown();
// Live mean-field scenes make their next bleach basis ahead on a thread of their own (WidefieldScene::SetAsyncBasis;
// the MM adapter's live mode, 2026-10-29). Off by default: the viewer's and the cli's live frames (LiveScope) stay a
// function of their requests (a session replayed = the same next frame). Hosts that unload call
// WidefieldAsyncBasisShutdown (WidefieldRender.h).
void SetLiveAsyncBasis(bool on);
// The shortcuts a moving live FOV takes, each leaving every frame the same (2026-11-13): a moved rect's dye counts from
// the last count of its size (strips left and entered), the WideField kernel spectra kept across a rect move, and the
// per-dye windows fetched only for the structures that need them. On by default; off = the whole-rect counts, kernels
// per rect and every structure's windows, as before (ctest live_scope compares the two).
void SetScopeShortcuts(bool on);
bool ScopeShortcuts();
// A process-wide GPU host for the blink splat + camera noise (SplatGpuHost, SplatGpu.h; the viewer's WebGPU,
// cli/gpu_js_backend.cpp), made by make on its first use (nullptr, info = why: the CPU renders): a movie that applies its own noise splats its
// blinks (the groups with a diffraction kernel, up to 4) and draws the noise there, the rest of each frame's light
// drawn on the CPU as before. Frames within float32 rounding of the CPU's. Unset (the default): the CPU.
class SplatGpuHost;
void SetDefaultBlinkSplatGpu(std::function<std::unique_ptr<SplatGpuHost>(std::string& info)> make);
SplatGpuHost* DefaultBlinkSplatGpu();
std::string DefaultBlinkSplatGpuInfo();
// A synchronous GPU host for the mean-field scenes of live frames (RenderScopePhotons with carryRunningImages:
// LiveScope; 2026-11-29, the viewer's WebGPU through cli/gpu_js_backend.cpp): made by `make` on the first such frame
// (nullptr, info = why: the CPU), used as FluorescenceMovie::Begin's accel. Scenes that shift (drift), a stepping
// pattern's states and scenes too large for it stay on the CPU, as with the adapter's Direct3D 11 host.
void SetDefaultLiveWidefieldAccel(std::function<std::unique_ptr<WidefieldAccelerator>(std::string& info)> make);
WidefieldAccelerator* DefaultLiveWidefieldAccel();
// Live dye counts: the dye index made ahead on a thread of its own (native builds); hosts that unload join it here.
void DyeIndexPrefetchShutdown();
class MemoryReport;
// What the engine's caches hold (MemoryReport.h): the PSF kernel stacks (the memo's, the mean-field scenes', the
// beads'), the mean-field scenes, the background and slide maps, the dye indexes, the live running images. Between
// movies (it takes the movie cache's lock).
void ScopeMemoryReport(MemoryReport& r);

// One blink group of a FluorescenceSimplePlan (a blinking label's main state):
// its kernel, photons per blink and events, and the frames whose blinks the
// host splats itself (splatFrame[f]; 0: binned or mean-field, in the
// populationsOnly image).
struct FluorescenceSimpleGroup
{
   const PsfKernelCache* kernel = nullptr;   // nullptr: the Gaussian of sigmaPx
   double photonsPerBlink = 0, sigmaPx = 1;
   double minPhotons = 0;   // blink-min-photons: dimmer blinks in a frame are not splatted
   const std::vector<BlinkEvent>* events = nullptr;
   std::vector<char> splatFrame;
};

// What the adapter's GPU splat + noise path needs: the movie's blink groups
// (one per blinking label, in render order: the microtubules and the nuclear
// pores labelled at once are two) and the background. The background and the
// blinks are splatted from this; the continuous populations (populations:
// there are some) and the blinks of binned or mean-field frames, if any, come
// from Render with populationsOnly and are added before the noise.
struct FluorescenceSimplePlan
{
   bool ok = false;
   std::vector<FluorescenceSimpleGroup> groups;
   double backgroundPhotons = 0;
   // The excitation's background per pixel (a shaped beam, the imager's column; photons per frame before the fade),
   // nullptr: backgroundPhotons everywhere. Borrowed from the movie.
   const std::vector<float>* backgroundMap = nullptr;
   bool populations = false;
};

class LightHistory;
struct LightState;
class FluorescenceMovie
{
public:
   FluorescenceMovie();
   ~FluorescenceMovie();
   // accel (optional): a synchronous GPU host for the mean-field scenes (the
   // adapter's Direct3D 11 one); their images are then made at once on it.
   // history and light (optional, LightHistory.h): a host's light history and
   // this movie's light; every dye then reads its clock from the history's map
   // (LightHistory::BuildMap, over the query; the spec's start-sec is the
   // sample's time the movie starts at, the history's T or later) instead of
   // start-sec. Read during Begin only.
   bool Begin(const ScopeSpec& spec, bool gpuMode, std::string& err, WidefieldAccelerator* accel = nullptr,
              LightHistory* history = nullptr, const LightState* light = nullptr);
   // Live (a movie per frame at a host clock): the per-dye populations' running
   // images carry over to the next movie in this process at the same geometry,
   // which then splats only the dyes whose windows changed (float rounding may
   // differ from a fresh build; off by default: stacks stay reproducible).
   // Call before Begin.
   void CarryRunningImages(bool on);
   // Live under drift (a movie per frame, the pose moving a little each frame): the mean-field scenes stay posed at an
   // anchor within kMeanFieldAnchorUm of the FOV (kept in this process across movies) and their images are shifted to
   // the FOV by a phase ramp (exact, band-limited; the drift movies' RenderShiftedImages), instead of a new scene pose
   // and a refocus of every dye plane per frame (~0.3 s). Off by default (= the cli and the JS). Call before Begin.
   void AnchorMeanField(bool on);
   int MeanFieldScenes() const;
   WidefieldScene& MeanFieldScene(int i);
   // The images of scene i (one per job channel); false if they do not fit.
   bool SetMeanFieldImages(int i, std::vector<std::vector<float>>& images);
   void ComputeCpuImages();
   FluorescenceSimplePlan SimplePlan() const;
   // Whether the movie has continuous populations (mean-field or per dye).
   bool HasPopulations() const;
   bool Render(const std::function<bool(long, const std::vector<uint16_t>&)>& onFrame, ScopeMovieInfo& info,
               std::string& err, const ScopeProgress* progress = nullptr,
               const FluorescenceFrameOptions* options = nullptr);

private:
   struct Impl;
   std::unique_ptr<Impl> impl_;
};

// Warms the shared world's caches around the spec's FOV (SampleSource::
// Prefetch over the spec's query at its time, xy margin, at most budgetMs).
// history and light (optional): the dyes' clocks from the history's map with
// that light (FluorescenceMovie::Begin's).
bool PrefetchScope(const ScopeSpec& spec, double marginUm, double budgetMs, LightHistory* history = nullptr,
                   const LightState* light = nullptr);

// Which lights are on (JS scopeLights): light-epi (the lasers' shutter) and
// light-trans (the lamp's), each 1 open / 0 closed / -1 from modality
// (Fluorescence: epi, BrightField: trans).
void ScopeLights(const ScopeSpec& spec, bool& epi, bool& trans);

// Renders the movie, calling onFrame(f, adu) for f = 0..frames-1 (return
// false to stop). False (with err) on a failure. The lights choose the
// imaging: epi only = fluorescence, trans only = BrightField, both = the
// fluorescence photons plus the BrightField photons x the camera's QE at the
// lamp wavelength through one noise chain, none = dark frames.
bool RenderScopeMovie(const ScopeSpec& spec, const std::function<bool(long, const std::vector<uint16_t>&)>& onFrame,
                      ScopeMovieInfo& info, std::string& err, const ScopeProgress* progress = nullptr);

// ---- a movie in strips (2026-11-20, docs/dev/LARGE_RECORDS.md part B) ----
// The sensor's rows in strips, every frame of strip 1, then of strip 2, ...: each strip a window of the sensor
// (window-y0 / window-rows, ScopeWindowRows) with a margin of rows on each side that is rendered and cropped away
// (ScopeStripMarginPx: the PSF's and the mean field's reach and the drift, so every light reaching a strip's rows is
// in its window). onRows(f, y0, rows, px) gets frame f's sensor rows y0 .. y0 + rows - 1 (rows x width samples, in
// order of the strips); false stops. The strips' frames are the whole movie's: blinks, beads, background and camera
// noise to the last bits of rounding (positions in the window's frame), the FFT paths (mean field, BrightField)
// within rounding, binned blink frames decided per strip (its own density). A ground truth (ActiveGroundTruth) keeps
// what each strip owns (GroundTruth::Window), its frame rows once, the emitters sorted by frame at the end.
using ScopeRows = std::function<bool(long f, unsigned y0, unsigned rows, const uint16_t* px)>;
// The margin, rows (each side).
unsigned ScopeStripMarginPx(const ScopeSpec& spec);
// The strip height for a memory budget (bytes; 0: this machine's, MemoryBudgetBytes, or 2.5 GB in WebAssembly): the
// whole sensor when it fits, else the largest power-of-two share whose window's estimate (EstimateScopeMemory) fits,
// at least 4 margins. framesInFlight as EstimateScopeMemory's.
unsigned ScopeStripRows(const ScopeSpec& spec, int framesInFlight, double budgetBytes = 0);
// Whether a movie needs strips: a side past kMaxFovPx, or ScopeStripRows below the sensor's height.
bool ScopeNeedsStrips(const ScopeSpec& spec, int framesInFlight, double budgetBytes = 0);
// stripRows 0: ScopeStripRows. info: the first strip's, with the sensor's height. A spec with a window of its own is
// refused.
bool RenderScopeMovieStrips(const ScopeSpec& spec, unsigned stripRows, const ScopeRows& onRows, ScopeMovieInfo& info,
                            std::string& err, const ScopeProgress* progress = nullptr);

// BrightField (modality 1): the transmitted-light image at the spec's focus
// (BrightfieldScene), times bf-photons-per-px-per-sec x exposure, then the
// camera noise per frame (the specimen does not change between frames).
struct BrightfieldSpec;
bool ScopeBrightfieldSpec(const ScopeSpec& spec, BrightfieldSpec& bs, std::string& err);
bool RenderBrightfieldMovie(const ScopeSpec& spec,
                            const std::function<bool(long, const std::vector<uint16_t>&)>& onFrame,
                            ScopeMovieInfo& info, std::string& err);

// BrightField movie in steps, for the viewer's worker split (spec/PORT.md
// 15): Begin builds the shared world and scene with the per-source
// propagation deferred and exposes the phase screens; a helper's
// BeginFromPhase builds a scene from those screens alone (no world) and
// SourceImage computes one source's camera image; SetSourceImages forms the
// image from all sources' images (Sources() x Width x Height floats) exactly
// as the single-worker path does; Render makes the frames. Begin holds the
// movie cache's lock until the object is destroyed.
class BrightfieldMovie
{
public:
   BrightfieldMovie();
   ~BrightfieldMovie();
   bool Begin(const ScopeSpec& spec, bool deferSources, std::string& err);
   bool BeginFromPhase(const ScopeSpec& spec, int slices, double zTopUm, double objectZUm,
                       const std::vector<float>& phase, const std::vector<float>& atten, std::string& err);
   unsigned Width() const;
   unsigned Height() const;
   long Frames() const;
   int Sources() const;
   int Slices() const;
   unsigned GridNx() const;
   unsigned GridNy() const;
   double ZTopUm() const;
   double ObjectZUm() const;
   const std::vector<float>& Phase() const;
   const std::vector<float>& Atten() const;
   bool SourceImage(int s, std::vector<float>& out, std::string& err);
   bool SetSourceImages(const float* slots);
   bool ImageCached() const;   // the scene already holds the image at the movie's focus (a repeat): no sources to compute
   bool Render(const std::function<bool(long, const std::vector<uint16_t>&)>& onFrame, ScopeMovieInfo& info,
               std::string& err);

private:
   struct Impl;
   std::unique_ptr<Impl> impl_;
};

} // namespace sim
