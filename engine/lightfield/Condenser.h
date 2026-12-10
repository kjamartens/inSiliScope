// SPDX-License-Identifier: BSD-3-Clause
// The transmitted lamp's condenser as source points: plane waves filling the condenser aperture (Abbe illumination; spec/BRIGHTFIELD.md).

#pragma once

#include <vector>

namespace sim {

// A source's tilt on a periodic grid of Lx x Ly um: k = 2 pi (mx / Lx, my / Ly).
struct CondenserSource
{
   int mx, my;
};

// n source points over the condenser's aperture (NA condenserNa; k0 = 2 pi / lambda, rad per um): an equal-area
// Fibonacci disk, each snapped to the grid. One point, or condenserNa 0: on axis.
std::vector<CondenserSource> CondenserSources(int n, double condenserNa, double k0, double LxUm, double LyUm);

} // namespace sim
