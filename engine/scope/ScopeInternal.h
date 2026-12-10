// SPDX-License-Identifier: BSD-3-Clause
// What the orchestrator's own files (engine/scope) share among themselves: not for a consumer.
// (Was in ScopeMovie.cpp; a file of the orchestrator since 2026-12-10.)
#pragma once

#include "catalog/Catalog.h"
#include "imaging/PsfTypes.h"
#include "lightfield/Excitation.h"
#include "lightfield/LightPath.h"
#include "photons/LabelPhysics.h"
#include "photons/SlideEmission.h"
#include "scope/ScopeMovie.h"

#include <string>
#include <vector>

namespace sim {

// The structures' option prefixes: the targets of data/specimens.json (JS world.js STRUCTURES), index = ISC_STRUCT_*.
const char* StructurePrefix(int s);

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
const TargetText& TextOf(const TargetData& t);

// "zern.<j>", j = 0..27: Zernike coefficient j in waves, replacing the
// preset's. Returns j, or -1.
int ZernikeKeyIndex(const std::string& name);

// A dye override key `<prefix>-dye.<field>` (structure = its index) or
// `dye<N>.<field>` (slot N - 1, structure -1). JS DYE_OVERRIDE.
struct OverrideKey
{
   int structure = -1, slot = -1;
   std::string field;
};
bool ParseOverrideKey(const std::string& k, OverrideKey& out);

// Whether the option table has an option of this name.
bool IsNamedOption(const std::string& name);

// ---- SpecCamera.cpp ----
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

bool MakeScopeCamera(const ScopeSpec& spec, ScopeCamera& c, std::string& err);

// ---- SpecLight.cpp ----
bool MakeScopeLightPath(const ScopeSpec& specIn, const ScopeCamera& camera, LightPath& lp, std::string& err);
void AppendBeamKey(std::vector<double>& key, const ExcitationSpec& e);

// ---- SpecTestTarget.cpp ----
bool TestTargetPhotophysics(const LightPath& lp, std::vector<SlideComponent>& out, std::string& err);

// ---- SpecLabels.cpp ----
bool MakeScopeLabels(const ScopeSpec& spec, const LightPath& lp, std::vector<LabelPhysics>& labels,
                            std::string& err);

// ---- SpecPsf.cpp ----
bool FiducialPsfRequest(const ScopeSpec& spec, double wavelengthNm, PsfGeneratorRequest& req, std::string& err);
double GaussianSigmaPx(double lambdaNm, double na, double pixelNm);

// ---- MemoryEstimate.cpp ----
// A dye of a blink mode (DNA-PAINT, dSTORM, PALM) in the core, bytes (55 less the 16 the dye record lost, 2026-11-27:
// 32 -> 16 bytes): the memory estimate's, and the strips' dye cap.
constexpr double kEstBlinkDyeBytes = 39;

// ---- Prefetch.cpp ----
bool PrepareScope(const ScopeSpec& spec, ScopeMovieInfo& info, std::string& err);

// ---- ScopeMovie.cpp ----
// A host's map spans the query and this margin (um; the mean-field scenes' tiles, an anchored scene up to
// kMeanFieldAnchorUm off).
constexpr double kMapMarginUm = 2.0;

} // namespace sim
