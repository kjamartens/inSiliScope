// SPDX-License-Identifier: BSD-3-Clause
// The memory estimate's share of the detector: bytes per pixel of the noise and background maps and of the frames in flight.
// (2026-12-16, the engine as libraries, phase 5d: out of scope/MemoryEstimate.cpp. The numbers were fitted to measured
// peaks -- private bytes, cli, 12 threads, 2026-11-18; spec/ALGORITHM.md "Memory estimate" -- each on the high side.)
#pragma once

#include <algorithm>

namespace sim {
namespace detector {

constexpr double kEstPixelBytes = 16;              // per pixel: noise maps, background map
constexpr double kEstFramePixelBytes = 14;         // per pixel and frame in flight: photons and ADU

inline double EstimateFrameBytes(double px, int framesInFlight)
{
   return px * (kEstPixelBytes + kEstFramePixelBytes * std::max(1, framesInFlight));
}

} // namespace detector
} // namespace sim
