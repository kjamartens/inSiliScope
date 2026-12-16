// SPDX-License-Identifier: BSD-3-Clause
// ctest splat_d3d11: the adapter's Direct3D 11 blink splat + noise (engine/gpu/SplatD3D11) against the CPU on a batch
// of frames with a background map, per-frame scales and extra photons, sCMOS and EMCCD; prints a hash of the GPU
// frames, and with --ref <file> compares it with the one kept there (written when the file is missing): a GPU's
// frames are its own, so the kept hash holds on one machine and driver only.
//
//   Windows: ctest splat_d3d11 (skipped -- exit code 77 -- when there is no hardware Direct3D 11 device).
#include "gpu/SplatD3D11.h"
#include "imaging/EmitterSplat.h"
#include "imaging/PsfKernelCache.h"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <random>
#include <string>
#include <vector>

using namespace sim;

static uint64_t Fnv(uint64_t h, const std::vector<uint16_t>& v)
{
   for (uint16_t x : v)
   {
      h = (h ^ (x & 0xffu)) * 1099511628211ULL;
      h = (h ^ (x >> 8)) * 1099511628211ULL;
   }
   return h;
}

int main(int argc, char** argv)
{
   std::string refPath;
   for (int i = 1; i + 1 < argc; ++i)
      if (!std::strcmp(argv[i], "--ref"))
         refPath = argv[i + 1];
   std::string info;
   std::unique_ptr<GpuSimulator> gpu = GpuSimulator::Create(info);
   std::printf("create: %s %s\n", gpu ? "OK" : "unavailable", info.c_str());
   if (!gpu)
   {
      std::printf("no usable Direct3D 11 device: skipped\n");
      return 77;
   }
   // A small kernel and 600 blinks over 5 frames on a 96 x 64 sensor.
   PsfGeneratorRequest req;
   req.model = PsfModelKind::GibsonLanniZernike;
   req.wavelengthNm = 670;
   req.na = 1.4;
   req.pixelSizeNm = 100;
   req.oversampling = 4;
   req.kernelHalfWidthPx = 6;
   req.nz = 5;
   req.zStepNm = 100;
   req.interpMode = PsfInterpMode::Cubic;
   PsfKernelCache kernel;
   PsfKernelMemo memo;
   std::string err;
   if (!ComputePsfKernelCache(memo, req, kernel, err) || !kernel.valid)
   {
      std::printf("no check kernel (%s)\n", err.c_str());
      return 1;
   }
   const unsigned W = 96, H = 64;
   const long NF = 5;
   const size_t n = static_cast<size_t>(W) * H;
   std::mt19937_64 rng(12345);
   std::uniform_real_distribution<double> u(0.0, 1.0);
   std::vector<BlinkEvent> evs(600);
   for (BlinkEvent& e : evs)
   {
      e.xUm = 9.6 * u(rng);
      e.yUm = 6.4 * u(rng);
      e.zNm = 300 * u(rng) - 150;
      e.tStart = (NF + 1) * u(rng) - 1.0;
      e.tEnd = e.tStart + 0.5 + 1.5 * u(rng);
      e.brightness = 0.5 + u(rng);
   }
   PixelOffsetMap off;
   PixelGainMap gain;
   PixelReadNoiseMap rn;
   off.Generate(W, H, 100, 2, rng);
   gain.Generate(W, H, 0.25, 0.005, rng);
   rn.Generate(W, H, 1.2, 0.2, rng);
   // The background before each frame's scale, and each frame's extra photons (frame 2 has none).
   std::vector<float> bg(n);
   for (unsigned y = 0; y < H; ++y)
      for (unsigned x = 0; x < W; ++x)
         bg[static_cast<size_t>(y) * W + x] = 12.0f + 0.1f * x + 0.05f * y;
   std::vector<std::vector<float>> extra(static_cast<size_t>(NF), std::vector<float>(n));
   for (long f = 0; f < NF; ++f)
      for (size_t i = 0; i < n; ++i)
         extra[static_cast<size_t>(f)][i] = static_cast<float>(3.0 + 2.0 * std::sin(0.01 * i + f));
   bool okAll = true;
   uint64_t hash = 1469598103934665603ULL;
   for (int emccd = 0; emccd < 2; ++emccd)
   {
      CameraNoiseParams cam;
      cam.emccd = emccd != 0;
      cam.quantumEfficiency = 0.85;
      cam.darkCurrentElectrons = 0.05;
      cam.gainPhotonsPerAdu = 0.25;
      cam.readNoiseElectrons = 1.2;
      std::vector<std::vector<GpuSplatEmitter>> ems(static_cast<size_t>(NF));
      std::vector<uint32_t> frames;
      std::vector<double> scales;
      std::vector<std::vector<uint16_t>> gpuAdu(static_cast<size_t>(NF)), cpuAdu(static_cast<size_t>(NF));
      std::vector<std::vector<uint16_t>*> outs;
      std::vector<const std::vector<float>*> extras;
      for (long f = 0; f < NF; ++f)
      {
         const size_t k = static_cast<size_t>(f);
         const double scale = 1.0 - 0.1 * f;
         CollectGpuEmitters(evs, f, W, H, 100.0, 1500.0, 0.3, -0.2, kernel, 0.05, nullptr, ems[k]);
         frames.push_back(static_cast<uint32_t>(100 + f));
         scales.push_back(scale);
         outs.push_back(&gpuAdu[k]);
         extras.push_back(f == 2 ? nullptr : &extra[k]);
         // The CPU's frame: the background x its scale, the blinks, the extra photons, the noise chain.
         std::vector<float> cpu(n);
         for (size_t i = 0; i < n; ++i)
            cpu[i] = static_cast<float>(bg[i] * static_cast<float>(scale));
         RenderExtras into;
         into.accumulate = true;
         RenderPhotonImage(cpu, W, H, evs, f, 100.0, 1.3, 1500.0, 0.0, 0.3, -0.2, &kernel, 0.05, nullptr, nullptr, &into);
         if (f != 2)
            for (size_t i = 0; i < n; ++i)
               cpu[i] += extra[k][i];
         ApplyNoiseChain(cpu, cpuAdu[k], W, H, cam, off, gain, rn, 777u, static_cast<uint32_t>(100 + f), false, 0);
      }
      if (!gpu->SetKernels({ &kernel }, err) ||
          !gpu->SetStatic(W, H, off.offset, gain.gainPhotonsPerAdu, rn.readNoiseElectrons, bg, 0.0, cam, err) ||
          !gpu->RenderFrames(ems, frames, scales, cam, 777u, outs, err, &extras))
      {
         std::printf("%s: GPU failed (%s)\n", emccd ? "EMCCD" : "sCMOS", err.c_str());
         return 1;
      }
      size_t same = 0, emitters = 0;
      double diff = 0, mean = 0;
      for (long f = 0; f < NF; ++f)
      {
         const size_t k = static_cast<size_t>(f);
         emitters += ems[k].size();
         hash = Fnv(hash, gpuAdu[k]);
         if (gpuAdu[k].size() != n)
         {
            std::printf("frame %ld: %zu pixels\n", f, gpuAdu[k].size());
            return 1;
         }
         for (size_t i = 0; i < n; ++i)
         {
            same += cpuAdu[k][i] == gpuAdu[k][i];
            diff += std::abs(static_cast<double>(cpuAdu[k][i]) - gpuAdu[k][i]);
            mean += cpuAdu[k][i];
         }
      }
      const double share = static_cast<double>(same) / (n * NF);
      std::printf("%s: %ld frames, %zu emitters: %.3f %% of the pixels equal to the CPU's, mean |diff| %.4f ADU of %.1f\n",
                  emccd ? "EMCCD" : "sCMOS", NF, emitters, 100.0 * share, diff / (n * NF), mean / (n * NF));
      okAll = okAll && share > 0.99 && diff < 0.005 * mean && emitters > 300;
   }
   char text[32];
   std::snprintf(text, sizeof text, "%016llx", static_cast<unsigned long long>(hash));
   std::printf("GPU frames hash %s\n", text);
   if (!refPath.empty())
   {
      std::ifstream in(refPath);
      std::string ref;
      if (in >> ref)
      {
         std::printf("kept hash %s: %s\n", ref.c_str(), ref == text ? "the same" : "DIFFERENT");
         okAll = okAll && ref == text;
      }
      else
      {
         std::ofstream(refPath) << text << "\n";
         std::printf("kept in %s\n", refPath.c_str());
      }
   }
   std::printf(okAll ? "ALL OK\n" : "FAILED\n");
   return okAll ? 0 : 1;
}
