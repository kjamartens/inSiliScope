// SPDX-License-Identifier: BSD-3-Clause
// A movie's camera maps: the per-pixel offset, gain and read-noise maps and the noise seed a RandomSeed gives, for the
// whole sensor or a window of its rows, and the last whole-sensor ones kept (SharedNoise).
// (Was in scope/Movie.cpp; a file of the detector since 2026-12-10.)
#pragma once

#include "detector/Camera.h"

#include <cstdint>
#include <memory>
#include <random>

namespace sim {

// The camera's noise maps and seeds for a RandomSeed (StackGenerationWorker).
struct NoiseSetup
{
   PixelOffsetMap offsetMap;
   PixelGainMap gainMap;
   PixelReadNoiseMap rnMap;
   uint32_t noiseSeed = 0;
   uint32_t pixelBase = 0;   // a window's first pixel on the sensor (ApplyNoiseChain)
   NoiseSetup(long seed, unsigned W, unsigned H, const CameraParams& p)
   {
      std::mt19937_64 rng(static_cast<uint64_t>(seed));
      offsetMap.Generate(W, H, p.offsetAdu, p.offsetStdAdu, rng);
      gainMap.Generate(W, H, p.gainPhotonsPerAdu, p.pixelGainStdFraction, rng);
      rnMap.Generate(W, H, p.readNoiseElectrons, p.pixelReadNoiseStdFraction, rng);
      noiseSeed = static_cast<uint32_t>(static_cast<uint64_t>(seed) ^ 0x9E3779B9ULL);
   }
   // A host's own maps (copied).
   NoiseSetup(const PixelOffsetMap& offset, const PixelGainMap& gain, const PixelReadNoiseMap& readNoise, uint32_t seed,
              uint32_t firstPixel)
      : offsetMap(offset), gainMap(gain), rnMap(readNoise), noiseSeed(seed), pixelBase(firstPixel)
   {
   }
   // A window (window-rows): the sensor's maps' rows rowY0 .. rowY0 + H - 1, the noise drawn at the sensor's pixels.
   NoiseSetup(long seed, unsigned W, unsigned H, unsigned sensorH, unsigned rowY0, const CameraParams& p)
   {
      std::mt19937_64 rng(static_cast<uint64_t>(seed));
      offsetMap.Generate(W, sensorH, p.offsetAdu, p.offsetStdAdu, rng, rowY0, H);
      gainMap.Generate(W, sensorH, p.gainPhotonsPerAdu, p.pixelGainStdFraction, rng, rowY0, H);
      rnMap.Generate(W, sensorH, p.readNoiseElectrons, p.pixelReadNoiseStdFraction, rng, rowY0, H);
      noiseSeed = static_cast<uint32_t>(static_cast<uint64_t>(seed) ^ 0x9E3779B9ULL);
      pixelBase = rowY0 * W;
   }
};

// A movie's camera maps: a function of the seed, the size and the camera's six numbers, so the last ones made are
// kept (2026-11-29: three maps of normals from one serial generator at every movie's start -- every live frame's).
// A window's (a strip's rows) are made each time.
std::shared_ptr<const NoiseSetup> SharedNoise(long seed, unsigned W, unsigned H, unsigned sensorH, unsigned rowY0,
                                              bool window, const CameraParams& p);

} // namespace sim
