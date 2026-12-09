// SPDX-License-Identifier: BSD-3-Clause
// What a camera preset of the catalog means for the detector: its gain for the imaging at hand, an EMCCD's
// pre-amplifier sensitivity and EM gain. (Was in Catalog.h / DyeLibrary.h; a header of its own since 2026-12-09.)
#pragma once

#include "catalog/Catalog.h"

#include <algorithm>
#include <cmath>

namespace sim {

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

} // namespace sim
