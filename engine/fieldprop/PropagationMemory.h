// SPDX-License-Identifier: BSD-3-Clause
// The memory estimate's share of the field propagation: bytes of a BrightField scene's grid.
// (2026-12-16, the engine as libraries, phase 5d: out of scope/MemoryEstimate.cpp. The numbers were fitted to measured
// peaks -- private bytes, cli, 12 threads, 2026-11-18; spec/ALGORITHM.md "Memory estimate" -- each on the high side.)
#pragma once

namespace sim {
namespace fieldprop {

constexpr double kEstBrightfieldCellBytes = 220;   // per BrightField grid cell, plus 5 per condenser source

// The field's pixels at up x up grid cells each, with the condenser's sources.
inline double EstimateBrightfieldBytes(double px, double up, int sources)
{
   return px * up * up * (kEstBrightfieldCellBytes + 5.0 * sources);
}

} // namespace fieldprop
} // namespace sim
