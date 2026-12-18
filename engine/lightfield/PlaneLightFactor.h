// SPDX-License-Identifier: BSD-3-Clause
// A 3D excitation's factor per dye plane and grid cell, as the plane convolution asks for it (an interface; the host's light implements it).

#pragma once

#include <cstddef>
#include <vector>

namespace sim {

// A 3D excitation's factor per dye plane and grid cell (Excitation.h; JS widefield.js meanFieldImage weightFor): every
// channel's dyes in world plane k ([k dz, (k + 1) dz) um) at the cell centre (xUm, yUm from the optical axis) count
// with their weight x At(k, ...). Pure (called from worker threads); key identifies the values, so a scene keeps its
// plane spectra while an equal factor is set again.
class PlaneLightFactor
{
public:
   virtual ~PlaneLightFactor() = default;
   virtual float At(long k, double z0Um, double z1Um, double xUm, double yUm) const = 0;
   // At at n cells of plane k (2026-11-11; out[i] = At(k, z0, z1, x[i], y[i]) bit for bit): a factor that can make
   // its plane's parts once overrides it.
   virtual void AtCells(long k, double z0Um, double z1Um, const double* xUm, const double* yUm, size_t n,
                        float* out) const
   {
      for (size_t i = 0; i < n; ++i)
         out[i] = At(k, z0Um, z1Um, xUm[i], yUm[i]);
   }
   std::vector<double> key;
};

} // namespace sim
