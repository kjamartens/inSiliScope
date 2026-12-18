// SPDX-License-Identifier: BSD-3-Clause
// The photon shot noise of image formation: a Poisson draw per pixel on a counter stream of its own.
#include "imaging/ShotNoise.h"

#include "base/CounterRng.h"
#include "base/Parallel.h"

#include <algorithm>

namespace sim {
namespace imaging {

void DrawShotNoise(std::vector<float>& photons, std::vector<float>* electrons, unsigned width, unsigned height,
                   uint32_t seed, uint32_t frame, bool parallel, uint32_t pixelBase)
{
   const size_t n = static_cast<size_t>(width) * height;
   if (photons.size() < n || (electrons && electrons->size() < n))
      return;
   float* const ph = photons.data();
   float* const el = electrons ? electrons->data() : nullptr;
   const uint32_t shot = ShotNoiseSeed(seed);
   auto rows = [&](unsigned y0, unsigned y1) {
      CounterRng u(shot, frame);
      const size_t i0 = static_cast<size_t>(y0) * width, i1 = static_cast<size_t>(y1) * width;
      for (size_t i = i0; i < i1; ++i)
      {
         const double expected = std::max(0.0, static_cast<double>(ph[i]));
         if (el)
            el[i] = expected > 0.0
               ? static_cast<float>(std::min(1.0, std::max(0.0, static_cast<double>(el[i])) / expected)) : 0.0f;
         u.Pixel(static_cast<uint32_t>(i) + pixelBase);
         ph[i] = static_cast<float>(CounterPoisson(expected, u));
      }
   };
   if (!parallel)
   {
      rows(0, height);
      return;
   }
   const unsigned bands = std::max(1u, std::min(height, 64u));
   ParallelFor(bands, [&](unsigned b) {
      rows(static_cast<unsigned>(static_cast<size_t>(height) * b / bands),
           static_cast<unsigned>(static_cast<size_t>(height) * (b + 1) / bands));
   });
}

} // namespace imaging
} // namespace sim
