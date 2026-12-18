// SPDX-License-Identifier: BSD-3-Clause
// The detector's C ABI (include/insiliscope/detector.h): a detector::Camera behind an opaque handle.
#include "insiliscope/detector.h"

#include "detector/Camera.h"
#include "detector/CameraStage.h"

#include <cmath>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

using namespace sim;

struct IscCamera
{
   // The settings, with the engine's defaults (scope/Options.cpp).
   double qe = 0.85, darkPerSec = 1.03, exposureMs = 50, gain = 0.25, offset = 100, offsetStd = 0.5, readNoise = 1.2;
   double gainStdPct = 0.5, readNoiseStdPct = 20, emccd = 0, emGain = 300, cic = 0.002, bitDepth = 16, seed = 42;

   std::unique_ptr<detector::Camera> camera;
   int w = 0, h = 0;
   std::string error;

   // As scope/Setup.cpp fills a movie's camera parameters.
   CameraParams Params() const
   {
      CameraParams p;
      p.quantumEfficiency = qe;
      p.darkCurrentElectronsPerFrame = darkPerSec * exposureMs / 1000.0;
      p.gainPhotonsPerAdu = gain;
      p.offsetAdu = offset;
      p.offsetStdAdu = offsetStd;
      p.readNoiseElectrons = readNoise;
      p.emccd = emccd != 0;
      p.pixelGainStdFraction = p.emccd ? 0.0 : gainStdPct / 100.0;
      p.pixelReadNoiseStdFraction = p.emccd ? 0.0 : readNoiseStdPct / 100.0;
      p.emGain = emGain;
      p.cicElectrons = cic;
      p.bitDepth = static_cast<int>(bitDepth);
      return p;
   }
   // The camera of the settings for a w x h sensor (kept until a setting or the size changes).
   bool Camera(int32_t W, int32_t H)
   {
      if (W < 1 || H < 1 || W > 16384 || H > 16384)
      {
         error = "the sensor: 1 to 16384 pixels a side";
         return false;
      }
      if (!camera || W != w || H != h)
      {
         camera = detector::MakeCamera(static_cast<long>(seed), static_cast<unsigned>(W), static_cast<unsigned>(H),
                                       static_cast<unsigned>(H), 0, false, Params());
         w = W;
         h = H;
      }
      return camera != nullptr;
   }
};

namespace {

template <class F> int32_t Guard(IscCamera* c, F&& f)
{
   if (!c)
      return -1;
   try
   {
      c->error.clear();
      return f();
   }
   catch (const std::exception& x)
   {
      c->error = x.what();
   }
   catch (...)
   {
      c->error = "failed";
   }
   return -1;
}

bool Sized(IscCamera* c, const void* in, const void* out, int32_t w, int32_t h, int32_t cap)
{
   if (!in || !out || w < 1 || h < 1 || static_cast<long long>(w) * h > cap)
   {
      c->error = "an image, an output buffer and cap at least w x h";
      return false;
   }
   return true;
}

} // namespace

extern "C" {

int32_t isc_detector_abi_version(void) { return ISC_DETECTOR_ABI_VERSION; }

IscCamera* isc_detector_camera_new(void)
{
   try
   {
      return new IscCamera();
   }
   catch (...)
   {
      return nullptr;
   }
}

void isc_detector_camera_free(IscCamera* c) { delete c; }

const char* isc_detector_camera_error(const IscCamera* c) { return c ? c->error.c_str() : "no handle"; }

int32_t isc_detector_camera_set(IscCamera* c, const char* name, double v)
{
   if (!name)
      return -1;
   return Guard(c, [&]() -> int32_t {
      const std::string k = name;
      struct Row { const char* name; double IscCamera::*field; double lo, hi; bool whole; };
      static const Row rows[] = {
         { "qe", &IscCamera::qe, 0, 1, false },
         { "dark-per-sec", &IscCamera::darkPerSec, 0, 1e9, false },
         { "exposure-ms", &IscCamera::exposureMs, 0, 1e9, false },
         { "gain", &IscCamera::gain, 1e-6, 1e6, false },
         { "offset", &IscCamera::offset, 0, 65535, false },
         { "offset-std", &IscCamera::offsetStd, 0, 65535, false },
         { "read-noise", &IscCamera::readNoise, 0, 1e6, false },
         { "gain-std-pct", &IscCamera::gainStdPct, 0, 100, false },
         { "read-noise-std-pct", &IscCamera::readNoiseStdPct, 0, 100, false },
         { "emccd", &IscCamera::emccd, 0, 1, true },
         { "em-gain", &IscCamera::emGain, 1, 1e6, false },
         { "cic", &IscCamera::cic, 0, 1e6, false },
         { "bit-depth", &IscCamera::bitDepth, 8, 16, true },
         { "seed", &IscCamera::seed, 0, 2147483647.0, true },
      };
      for (const Row& r : rows)
         if (k == r.name)
         {
            if (!std::isfinite(v) || v < r.lo || v > r.hi || (r.whole && v != std::floor(v)))
            {
               c->error = k + ": " + (r.whole ? "a whole number " : "") + "from " + std::to_string(r.lo) + " to " +
                          std::to_string(r.hi);
               return -1;
            }
            c->*(r.field) = v;
            c->camera.reset();
            return 0;
         }
      c->error = k + ": no such setting";
      return -1;
   });
}

int32_t isc_detector_camera_frame(IscCamera* c, const float* photons, const float* electrons, int32_t w, int32_t h,
                                  uint32_t frame, uint16_t* out, int32_t cap)
{
   return Guard(c, [&]() -> int32_t {
      if (!Sized(c, photons, out, w, h, cap) || !c->Camera(w, h))
         return -1;
      const size_t n = static_cast<size_t>(w) * h;
      std::vector<float> p(photons, photons + n);
      std::vector<uint16_t> adu;
      if (electrons)
      {
         std::vector<float> e(electrons, electrons + n);
         c->camera->FrameInPlace(p, &e, frame, true, adu);
      }
      else
         c->camera->Frame(p, frame, true, adu);
      std::memcpy(out, adu.data(), n * sizeof(uint16_t));
      return static_cast<int32_t>(n);
   });
}

int32_t isc_detector_camera_detect(IscCamera* c, const float* photons, const float* qe, int32_t w, int32_t h,
                                   uint32_t frame, uint16_t* out, int32_t cap)
{
   return Guard(c, [&]() -> int32_t {
      if (!Sized(c, photons, out, w, h, cap) || !c->Camera(w, h))
         return -1;
      const size_t n = static_cast<size_t>(w) * h;
      const std::vector<float> p(photons, photons + n);
      std::vector<float> q;
      if (qe)
         q.assign(qe, qe + n);
      std::vector<uint16_t> adu;
      const NoiseSetup& m = c->camera->Maps();
      ApplyDetectorChain(p, qe ? &q : nullptr, adu, static_cast<unsigned>(w), static_cast<unsigned>(h),
                         c->camera->Params(), m.offsetMap, m.gainMap, m.rnMap, c->camera->Seed(), frame, true,
                         m.pixelBase);
      std::memcpy(out, adu.data(), n * sizeof(uint16_t));
      return static_cast<int32_t>(n);
   });
}

int32_t isc_detector_camera_map(IscCamera* c, int32_t which, int32_t w, int32_t h, float* out, int32_t cap)
{
   return Guard(c, [&]() -> int32_t {
      if (which < 0 || which > 2)
      {
         c->error = "which: 0 offset, 1 gain, 2 read noise";
         return -1;
      }
      if (!Sized(c, out, out, w, h, cap) || !c->Camera(w, h))
         return -1;
      const NoiseSetup& m = c->camera->Maps();
      const std::vector<float>& src = which == 0 ? m.offsetMap.offset : which == 1 ? m.gainMap.gainPhotonsPerAdu
                                                                                  : m.rnMap.readNoiseElectrons;
      const size_t n = static_cast<size_t>(w) * h;
      if (src.size() != n)
      {
         c->error = "the camera has no such map";
         return -1;
      }
      std::memcpy(out, src.data(), n * sizeof(float));
      return static_cast<int32_t>(n);
   });
}

} // extern "C"
