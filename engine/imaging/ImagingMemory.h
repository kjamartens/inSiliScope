// SPDX-License-Identifier: BSD-3-Clause
// The memory estimate's share of image formation: bytes of the PSF kernels and of a WideField target's mean-field grid.
// (2026-12-16, the engine as libraries, phase 5d: out of scope/MemoryEstimate.cpp. The numbers were fitted to measured
// peaks -- private bytes, cli, 12 threads, 2026-11-18; spec/ALGORITHM.md "Memory estimate" -- each on the high side.)
#pragma once

namespace sim {
namespace imaging {

constexpr double kEstKernelBytes = 0.40e9;         // one labelled target's PSF stack and its splat sums
constexpr double kEstWidefieldCellBytes = 600;     // per mean-field grid cell of a WideField target: spectra, images

inline double EstimateKernelBytes(int kernels) { return kernels * kEstKernelBytes; }
// A WideField target's scene: the field's pixels at up x up grid cells each.
inline double EstimateWidefieldSceneBytes(double px, double up) { return px * up * up * kEstWidefieldCellBytes; }

} // namespace imaging
} // namespace sim
