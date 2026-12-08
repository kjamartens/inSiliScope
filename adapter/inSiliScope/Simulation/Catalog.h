// SPDX-License-Identifier: BSD-3-Clause
// The catalog: the data generated from data/ (dyes and their states and modes, filters, light presets, cameras,
// specimens and targets, linkage presets, fiducial beads) with its accessors, and a structure's effective dye.
// (Was in DyeLibrary.h; a header of its own since 2026-12-08, so the light path reads the data without the dye
// physics. Code: DyeLibrary.cpp, DyeLibraryData.inc.)
#pragma once

#include "catalog/Spectra.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <vector>

namespace sim {

// "Not given" in the data (JSON null or a missing field): the JS `??` falls
// back to its default where the value is NaN here.
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// ---- the generated data's types (DyeLibraryData.inc) ----
struct SpectrumData { const char* key; const double* values; };
struct FilterData { const char* id; const char* name; const char* curve; IdealFilterSpec ideal; };
struct LightPresetData { const char* id; const char* name; double lasers[5]; const char* excitationFilter; const char* dichroic;
                         const char* emissionFilter; double bfpPosition; /* NaN: none (epi) */ };
enum CameraField { CAM_QE, CAM_READ_NOISE, CAM_GAIN, CAM_PREAMP, CAM_CIC, CAM_OFFSET, CAM_OFFSET_STD, CAM_DARK,
                   CAM_GAIN_STD_PCT, CAM_READ_NOISE_STD_PCT, CAM_BIT_DEPTH, CAM_GAIN_WF, CAM_PIXEL_UM, CAM_FIELDS };
struct CameraData { const char* id; const char* name; const char* type; const char* qeCurve; double v[CAM_FIELDS]; };
// A camera preset's gain (e-/ADU, per photoelectron) for the imaging at hand: CAM_GAIN_WF, when the preset has one,
// for WideField-only labels or BrightField, else CAM_GAIN (JS cameraPresetGain). NaN: the preset sets no gain.
inline double CameraPresetGain(const CameraData& c, bool wideFieldOrBrightField)
{
   return wideFieldOrBrightField && !std::isnan(c.v[CAM_GAIN_WF]) ? c.v[CAM_GAIN_WF] : c.v[CAM_GAIN];
}
// An EMCCD's EM gain follows from its gain: the gain (e-/ADU) is per photoelectron, i.e. the pre-amplifier
// sensitivity (e-/ADU after the EM register; the preset's CAM_PREAMP, 1 when it has none) divided by the EM gain.
// At least 1 (no multiplication). JS emGainFromGain.
constexpr double kDefaultPreampElectronsPerAdu = 1.0;
inline double CameraPreamp(const CameraData& c)
{
   return std::isnan(c.v[CAM_PREAMP]) ? kDefaultPreampElectronsPerAdu : c.v[CAM_PREAMP];
}
inline double EmGainFromGain(double preampElectronsPerAdu, double gainElectronsPerAdu)
{
   return gainElectronsPerAdu > 0.0 ? std::max(1.0, preampElectronsPerAdu / gainElectronsPerAdu) : 1.0;
}
struct StateData
{
   bool present;
   double exMaxNm, emMaxNm, extCoeff, qy;
   bool isDark;
   const char* ex;      // spectrum keys ("fp:<id>"), nullptr for a parametric or dark state
   const char* em;
   const char* emHex;   // emission colour
   bool parametric;
   double exPeakNm, emPeakNm, exWidthNm, emWidthNm;
   double lifetimeNs;   // fluorescence lifetime (the photon arrivals' single-photon cycle; PhotonArrivals.h); NaN: dark / absent
};
struct PrimedData { bool present; double primeLoNm, primeHiNm, convertLoNm, convertHiNm, perKWcm2SqPerSec; };
struct ModeData
{
   bool present;
   double laser, onSec, offSec, offSecBetweenBlinks, bleachProb, photonCV, initialOnSec, activation405PerKWcm2PerSec,
      spontaneousActivationPerSec, photonBudget, prePhotonBudget, kExcRef;
   PrimedData primed;
   const char* lightPreset;
   bool generic;
};
enum DyeMode { MODE_DSTORM = 0, MODE_PALM = 1, MODE_DNA_PAINT = 2, MODE_WIDEFIELD = 3, MODE_COUNT = 4 };   // = ISC_MODE_*
struct DyeData
{
   const char* id;
   const char* name;
   const char* defaultMode;
   double fluorescentFraction;
   StateData main, pre;
   ModeData modes[MODE_COUNT];
};

// ---- the library ----
const std::vector<std::string>& DyeIds();           // the library dyes
const std::vector<std::string>& DyeChoices();       // DyeIds() + Dye1, Dye2, Dye3 + None (a structure's dye)
int DyeNoneChoice();                                // None: no label, the target is off (issue 15; the last choice)
const std::vector<std::string>& DyeModeNames();     // dSTORM, PALM, DNA-PAINT, WideField
const std::vector<std::string>& ExcitationFilterIds();   // laser clean-up filters
const std::vector<std::string>& DichroicIds();
const std::vector<std::string>& EmissionFilterIds();
const std::vector<std::string>& CameraIds();
const std::vector<std::string>& LightPresetIds();
const std::vector<int>& LaserLines();               // 405, 488, 561, 640, 730
const DyeData& DyeAt(int i);
const FilterData& ExcitationFilterAt(int i);
const FilterData& DichroicAt(int i);
const FilterData& EmissionFilterAt(int i);
const CameraData& CameraAt(int i);
const LightPresetData* FindLightPreset(const std::string& id);
// A sampled spectrum by key ("fp:<id>"); nullptr if unknown.
const Spectrum* SpectrumByKey(const char* key);
int IndexOf(const std::vector<std::string>& list, const std::string& id);   // -1 if absent
const char* DefaultExcitationFilter();
const char* DefaultDichroic();
const char* DefaultEmissionFilter();
const char* DefaultCamera();

// The library has data for this dye in this mode (not the generic values every dye gets in every mode).
bool DyeHasModeData(int dye, int mode);
int DefaultDyeMode();                               // the library's default mode (DyeMode)

// ---- specimens and their targets (data/specimens.json; tools/gen_dye_library.mjs) ----
// A target: a labelled structure of a specimen. prefix: its engine options (<prefix>-dye, ...); structure: the core's
// ISC_STRUCT_* (= its index in TargetAt); the typical label per mode (library.json typicalLabels): the dye (index into
// DyeIds()) and the % of the sites labelled.
struct TargetData
{
   const char* id;
   const char* name;
   const char* prefix;
   const char* specimen;
   int structure;
   int typicalDye[MODE_COUNT];
   double typicalPct[MODE_COUNT];
   double paintKonPerMPerSec, paintOnSec;   // DNA-PAINT binding kinetics (data/specimens.json paint)
   double paintImagerNm;                     // the default imager concentration, nM
   int linkageDefault;   // its default linkage preset (index into LinkagePresetIds()); -1 = no linkage model
   bool defaultNone;     // its dye defaults to None (data/specimens.json defaultDye): off until labelled
};
// A label linkage preset (library.json linkagePresets; JS dyes.js linkedDye): the probe's rigid length from the
// binding site, its flexibility (ball radius), the chemical linker's length range, nm. structureDefault (the first,
// Legacy): each structure's built-in numbers (LegacyLinkageNm), no values of its own.
struct LinkagePresetData
{
   const char* id;
   const char* name;
   bool structureDefault;
   double nm[4];   // binderNm, binderFlexNm, linkerMinNm, linkerMaxNm (NaN for structureDefault)
};
const std::vector<std::string>& LinkagePresetIds();
const LinkagePresetData& LinkagePresetAt(int i);
// The structure's built-in linkage (core dyes.cpp LegacyLinkage, JS dyes.js LEGACY_LINKAGE), nm; false for a target
// without one.
bool LegacyLinkageNm(const char* targetId, double out[4]);
// The auto light preset's filters when the targets' presets differ (light_path.json multiTarget).
const char* MultiTargetDichroic();
const char* MultiTargetEmissionFilter();
struct SpecimenData
{
   const char* id;
   const char* name;
   int firstTarget, targetCount;   // its targets in TargetAt order (-1, 0: none, the bead sample)
   double bfpPosition;             // illumination.bfpPosition: in place of the light preset's (NaN = none)
   double fiducialDensity;         // fiducials.densityPerUm2: the bead density mounting it sets when none is (NaN = none)
   double fiducialAggregationPct;  // fiducials.aggregationPct: the aggregation mounting it sets when it is 0 (NaN = none)
   const char* lightPreset;        // the auto light preset when no target is labelled (nullptr: the first target's)
};
int TargetCount();
const TargetData& TargetAt(int i);
const std::vector<std::string>& SpecimenIds();
const SpecimenData& SpecimenAt(int i);

// ---- fiducial beads (data/fiducials; JS DYE_DATA.fiducials) ----
struct FiducialComponentData
{
   const char* id;
   const char* name;
   const char* ex;       // spectrum keys
   const char* em;
   double exPeakNm;      // the excitation spectrum's peak (the bleach half-time's reference)
   double emitters;      // equivalent dyes at the type's reference diameter
   bool bleaches;
};
struct FiducialTypeData
{
   const char* id;
   const char* name;
   double refDiameterNm;
   bool scatterGold;     // gold: elastic scatter of every laser line (GoldMie)
   int firstComponent, componentCount;
};
struct FiducialDefaultsData
{
   const char* type;
   double densityPerUm2, diameterNm, diameterCvPct;
   const char* height;
   double layerUm, bleachHalfSec, bleachRefKWcm2;
};
struct GoldMieData
{
   double lambdaMinNm, lambdaMaxNm, lambdaStepNm, diameterMinNm, diameterMaxNm, diameterStepNm;
   const double* scatteringUm2;   // [diameter][wavelength]
};
const std::vector<std::string>& FiducialTypeIds();
const FiducialTypeData& FiducialTypeAt(int i);
const FiducialComponentData& FiducialComponentAt(int i);   // FiducialTypeData::firstComponent + k
const FiducialDefaultsData& FiducialDefaults();
double FiducialEquivalentExtCoeff();
double FiducialEquivalentQy();
const GoldMieData& GoldMie();

// The override fields (`<prefix>-dye.<field>`, `dye<N>.<field>`; JS DYE_FIELDS), in their order.
const std::vector<std::string>& DyeFieldNames();

// ---- the effective dye of a structure ----
using DyeOverrides = std::map<std::string, double>;
struct DyeSlot
{
   int source = 0;   // a library dye
   DyeOverrides overrides;
};
struct EffectiveDye
{
   DyeData dye;      // the library entry with the overrides applied
   int mode = 0;     // DyeMode
};
// choice: index into DyeChoices(); modeIndex: DyeMode or -1 (the dye's
// default). The slot's overrides, then the structure's. False (with err) on
// an unknown field, a choice out of range, or a field the dye lacks.
bool MakeEffectiveDye(int choice, const std::vector<DyeSlot>& slots, const DyeOverrides& overrides, int modeIndex,
                      EffectiveDye& out, std::string& err);

} // namespace sim
