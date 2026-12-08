// SPDX-License-Identifier: BSD-3-Clause
// A spec: the named options of one microscope, sample and measurement with their values, as every part of the engine
// reads them; its text form, the options' parts and names, the mounted specimen, and the sensor's size.
// (Was in ScopeMovie.h; a header of its own since 2026-12-08, so a reader of options needs no movie header.
// Code: ScopeMovie.cpp.)
#pragma once

#include <map>
#include <string>
#include <utility>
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

} // namespace sim
