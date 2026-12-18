// SPDX-License-Identifier: BSD-3-Clause
// The memory estimate's share of the sample: bytes per labelled dye and per blink of a movie.
// (2026-12-16, the engine as libraries, phase 5d: out of scope/MemoryEstimate.cpp. The numbers were fitted to measured
// peaks -- private bytes, cli, 12 threads, 2026-11-18; spec/ALGORITHM.md "Memory estimate" -- each on the high side.)
#pragma once

namespace sim {
namespace sample {

// A dye of a blink mode (DNA-PAINT, dSTORM, PALM) in the core, bytes (55 less the 16 the dye record lost, 2026-11-27:
// 32 -> 16 bytes): the memory estimate's, and the strips' dye cap.
constexpr double kEstBlinkDyeBytes = 39;
constexpr double kEstContinuousDyeBytes = 25;      // a WideField dye: the core's and the dye index's
// A movie's blink (2026-11-20, the viewer module's heap): the host's event (88 bytes) and its group's copy, the core's
// schedule, the query rows (80 x 1.25) while they are read; on the high side.
constexpr double kEstEventBytes = 300;

// The labelled dyes of a field: its area and the dyes per um^2 of the blink modes and of the continuous ones.
inline double EstimateDyeBytes(double fieldUm2, double blinkPerUm2, double continuousPerUm2)
{
   return fieldUm2 * (blinkPerUm2 * kEstBlinkDyeBytes + continuousPerUm2 * kEstContinuousDyeBytes);
}
inline double EstimateEventBytes(double events) { return events * kEstEventBytes; }

} // namespace sample
} // namespace sim
