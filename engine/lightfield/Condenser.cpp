// SPDX-License-Identifier: BSD-3-Clause
// The condenser's source points (Condenser.h).

#include "lightfield/Condenser.h"

#include <algorithm>
#include <cmath>

namespace sim {

namespace {
const double kPi = 3.14159265358979323846;
}

std::vector<CondenserSource> CondenserSources(int n, double condenserNa, double k0, double LxUm, double LyUm)
{
   // Condenser source points: equal-area Fibonacci disk, snapped to the grid.
   std::vector<CondenserSource> src;
   const int ns = std::max(1, n);
   const double Lx = LxUm, Ly = LyUm;
   for (int i = 0; i < ns; ++i)
   {
      double kx = 0, ky = 0;
      if (ns > 1 && condenserNa > 0)
      {
         const double r = condenserNa * std::sqrt((i + 0.5) / ns), th = i * 2.399963229728653;
         kx = k0 * r * std::cos(th);
         ky = k0 * r * std::sin(th);
      }
      src.push_back({static_cast<int>(std::lround(kx * Lx / (2 * kPi))), static_cast<int>(std::lround(ky * Ly / (2 * kPi)))});
   }
   return src;
}

} // namespace sim
