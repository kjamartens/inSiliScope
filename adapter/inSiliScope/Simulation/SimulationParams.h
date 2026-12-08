// SPDX-License-Identifier: BSD-3-Clause
// The parameters of one frame as a host hands them over: the imaging part, the camera part, the sample drift and the
// frame time.
// (Was one struct in EmitterSplat.h; in parts since 2026-12-08, so the splat needs no camera or drift header.)
#pragma once

#include "motion/Drift.h"
#include "detector/Camera.h"
#include "imaging/EmitterSplat.h"

namespace sim {

struct SimulationParams : ImagingParams, CameraParams
{
   // Sample drift (Drift.h): directed part and random walk, xy and z.
   DriftSettings drift;
   // Wall-clock duration of one frame, seconds (derived from the camera's
   // current Exposure): the drift's step time, the background fade's clock.
   double frameDurationSec = 0.001;
};

} // namespace sim
