// SPDX-License-Identifier: BSD-3-Clause
// Image formation's C ABI (include/insiliscope/imaging.h): a PSF kernel stack behind an opaque handle.
#include "insiliscope/imaging.h"

#include "imaging/PsfKernelCache.h"
#include "imaging/PsfTypes.h"
#include "imaging/ZernikeModes.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <string>

using namespace sim;

struct IscPsf
{
   // The settings, with the engine's defaults (scope/Options.cpp).
   double wavelengthNm = 660, na = 1.4, nImm = 1.518, nSample = 1.518, pixelNm = 100;
   double oversampling = 6, maxSampleNm = 15, halfWidthNm = 7000, zRangeUm = 7, zStepUm = 0.1;
   double workingDistanceUm = 150, sampleDepthNm = 0, pupilSamples = 0;
   int mask = 0;
   double maskModes = 5, maskWaist = 1;
   ZernikeCoefficients zern = ZernikePresetCoefficients("MixedRealisticObjective");

   PsfKernelMemo memo;
   PsfKernelCache kernel;
   bool computed = false;
   std::string error;

   // As scope/SpecPsf.cpp ScopePsfRequest makes it from a spec.
   PsfGeneratorRequest Request() const
   {
      PsfGeneratorRequest req;
      req.model = PsfModelKind::GibsonLanniZernike;
      req.wavelengthNm = wavelengthNm;
      req.na = na;
      req.immersionIndex = nImm;
      req.pixelSizeNm = pixelNm;
      req.oversampling =
         CappedPsfOversampling(static_cast<int>(std::min(16.0, std::max(1.0, oversampling))), pixelNm, maxSampleNm);
      req.kernelHalfWidthPx =
         PsfKernelHalfWidthPx(std::min(20000.0, std::max(100.0, halfWidthNm)), pixelNm, wavelengthNm, na);
      const double step = std::max(zStepUm, 0.001);
      req.nz = static_cast<int>(std::lround(std::max(0.0, zRangeUm) / step)) + 1;
      req.zStepNm = step * 1000.0;
      req.sampleIndex = nSample;
      req.workingDistanceUm = workingDistanceUm;
      req.sampleDepthNm = sampleDepthNm;
      req.pupilSamples = static_cast<int>(std::max(0.0, pupilSamples));
      req.zernikeCoefficients = FormatZernikeCoefficients(zern, ',');
      req.maskType = mask == 1 ? PsfMaskType::DoubleHelix : PsfMaskType::None;
      req.maskModes = static_cast<int>(std::min(8.0, std::max(2.0, maskModes)));
      req.maskWaist = maskWaist;
      return req;
   }
};

extern "C" {

int32_t isc_imaging_abi_version(void) { return ISC_IMAGING_ABI_VERSION; }

IscPsf* isc_imaging_psf_new(void)
{
   try
   {
      return new IscPsf();
   }
   catch (...)
   {
      return nullptr;
   }
}

void isc_imaging_psf_free(IscPsf* p) { delete p; }

const char* isc_imaging_psf_error(const IscPsf* p) { return p ? p->error.c_str() : "no handle"; }

int32_t isc_imaging_psf_set(IscPsf* p, const char* name, double v)
{
   if (!p || !name)
      return -1;
   try
   {
      p->error.clear();
      const std::string k = name;
      const auto bad = [&](const char* why) {
         p->error = k + ": " + why;
         return -1;
      };
      if (!std::isfinite(v))
         return bad("not a finite number");
      struct Row { const char* name; double IscPsf::*field; double lo, hi; };
      static const Row rows[] = {
         { "wavelength-nm", &IscPsf::wavelengthNm, 200, 2000 }, { "na", &IscPsf::na, 0.05, 2 },
         { "n-immersion", &IscPsf::nImm, 1, 2 },                { "n-sample", &IscPsf::nSample, 1, 2 },
         { "pixel-nm", &IscPsf::pixelNm, 1, 10000 },            { "oversampling", &IscPsf::oversampling, 1, 16 },
         { "max-sample-nm", &IscPsf::maxSampleNm, 0, 10000 },   { "half-width-nm", &IscPsf::halfWidthNm, 100, 20000 },
         { "z-range-um", &IscPsf::zRangeUm, 0, 20 },            { "z-step-um", &IscPsf::zStepUm, 0.001, 20 },
         { "working-distance-um", &IscPsf::workingDistanceUm, 1, 100000 },
         { "sample-depth-nm", &IscPsf::sampleDepthNm, 0, 1e6 }, { "pupil-samples", &IscPsf::pupilSamples, 0, 4096 },
         { "mask-modes", &IscPsf::maskModes, 2, 8 },            { "mask-waist", &IscPsf::maskWaist, 0.01, 100 },
      };
      bool found = false;
      for (const Row& r : rows)
         if (k == r.name)
         {
            if (v < r.lo || v > r.hi)
            {
               p->error = k + ": from " + std::to_string(r.lo) + " to " + std::to_string(r.hi);
               return -1;
            }
            p->*(r.field) = v;
            found = true;
         }
      if (found)
         ;
      else if (k == "mask")
      {
         if (v != 0 && v != 1)
            return bad("0 None or 1 DoubleHelix");
         p->mask = static_cast<int>(v);
      }
      else if (k == "zernike-preset")
      {
         const std::vector<std::string>& names = ZernikePresetNames();
         if (v < 0 || v != std::floor(v) || v >= static_cast<double>(names.size()))
            return bad("a preset's index (0 None ...)");
         p->zern = ZernikePresetCoefficients(names[static_cast<size_t>(v)]);
      }
      else if (k.rfind("zernike.", 0) == 0)
      {
         char* end = nullptr;
         const long j = std::strtol(k.c_str() + 8, &end, 10);
         if (end == k.c_str() + 8 || *end != 0 || j < 0 || j >= static_cast<long>(p->zern.size()))
            return bad("an OSA / ANSI index 0..27");
         p->zern[static_cast<size_t>(j)] = v;
      }
      else
         return bad("no such setting");
      p->computed = false;
      return 0;
   }
   catch (...)
   {
      return -1;
   }
}

int32_t isc_imaging_psf_compute(IscPsf* p, double* out, int32_t cap)
{
   if (!p || !out || cap < ISC_IMAGING_PSF_INFO)
      return -1;
   try
   {
      p->error.clear();
      if (!p->computed)
      {
         const PsfGeneratorRequest req = p->Request();
         std::string err;
         if (!ComputePsfKernelCache(p->memo, req, p->kernel, err) || !p->kernel.valid)
         {
            p->error = err.empty() ? "the kernel could not be computed" : err;
            return -1;
         }
         p->computed = true;
      }
      const PsfKernelCache& c = p->kernel;
      out[0] = c.nz;
      out[1] = c.sizeOversampled;
      out[2] = c.oversampling;
      out[3] = p->pixelNm / std::max(1, c.oversampling);
      out[4] = c.zStepNm;
      out[5] = (c.nz - 1) / 2.0;
      return ISC_IMAGING_PSF_INFO;
   }
   catch (const std::exception& x)
   {
      p->error = x.what();
      return -1;
   }
   catch (...)
   {
      p->error = "failed";
      return -1;
   }
}

int64_t isc_imaging_psf_planes(IscPsf* p, int32_t z0, int32_t n, float* out, int64_t cap)
{
   if (!p)
      return -1;
   try
   {
      p->error.clear();
      if (!p->computed)
      {
         p->error = "no stack: call isc_imaging_psf_compute first (a setting changed since?)";
         return -1;
      }
      const PsfKernelCache& c = p->kernel;
      const int64_t per = static_cast<int64_t>(c.sizeOversampled) * c.sizeOversampled;
      if (!out || z0 < 0 || n < 0 || static_cast<int64_t>(z0) + n > c.nz || per * n > cap)
      {
         p->error = "planes: z0 and n within the stack, cap at least n x side x side";
         return -1;
      }
      const auto& planes = c.Planes();
      for (int32_t k = 0; k < n; ++k)
         std::memcpy(out + per * k, planes[static_cast<size_t>(z0 + k)].data(), static_cast<size_t>(per) * sizeof(float));
      return per * n;
   }
   catch (const std::exception& x)
   {
      p->error = x.what();
      return -1;
   }
   catch (...)
   {
      p->error = "failed";
      return -1;
   }
}

} // extern "C"
