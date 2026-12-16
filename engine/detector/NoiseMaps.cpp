// SPDX-License-Identifier: BSD-3-Clause
// A movie's camera maps: the per-pixel offset, gain and read-noise maps and the noise seed a RandomSeed gives, for the
// whole sensor or a window of its rows, and the last whole-sensor ones kept (SharedNoise).
// (Was in scope/Movie.cpp; a file of the detector since 2026-12-10.)
#include "detector/NoiseMaps.h"

#include <array>
#include <mutex>

namespace sim {

// A movie's camera maps: a function of the seed, the size and the camera's six numbers, so the last ones made are
// kept (2026-11-29: three maps of normals from one serial generator at every movie's start -- every live frame's).
// A window's (a strip's rows) are made each time.
std::shared_ptr<const NoiseSetup> SharedNoise(long seed, unsigned W, unsigned H, unsigned sensorH, unsigned rowY0,
                                              bool window, const CameraParams& p)
{
   if (window)
      return std::make_shared<const NoiseSetup>(seed, W, H, sensorH, rowY0, p);
   struct Kept
   {
      std::array<double, 9> key{};
      std::shared_ptr<const NoiseSetup> maps;
   };
   static std::mutex mutex;
   static Kept kept[2];   // most recent first
   const std::array<double, 9> key = { static_cast<double>(seed), static_cast<double>(W), static_cast<double>(H),
                                       p.offsetAdu, p.offsetStdAdu, p.gainPhotonsPerAdu, p.pixelGainStdFraction,
                                       p.readNoiseElectrons, p.pixelReadNoiseStdFraction };
   {
      std::lock_guard<std::mutex> g(mutex);
      for (Kept& k : kept)
         if (k.maps && k.key == key)
            return k.maps;
   }
   auto made = std::make_shared<const NoiseSetup>(seed, W, H, p);
   std::lock_guard<std::mutex> g(mutex);
   kept[1] = std::move(kept[0]);
   kept[0] = { key, made };
   return made;
}

} // namespace sim
