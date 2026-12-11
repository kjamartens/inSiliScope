// SPDX-License-Identifier: BSD-3-Clause
// The PSF a spec asks for: the kernel requests (the molecules', the beads'), the Zernike coefficients, the hosts'
// request hook, the CSLM pinhole's radius and re-scan, a label state's readout and the PSF preview.
// (Was in ScopeMovie.cpp; a file of the orchestrator since 2026-12-10.)
#include "scope/ScopeMovie.h"
#include "scope/ScopeInternal.h"

#include "scope/Setup.h"
#include "scope/ContextState.h"
#include "imaging/BeadKernel.h"
#include "imaging/EmitterSplat.h"
#include "imaging/PsfKernelCache.h"
#include "imaging/PsfTypes.h"
#include "imaging/ZernikeModes.h"

#include <algorithm>
#include <cmath>
#include <mutex>
#include <string>
#include <vector>

namespace sim {

double KernelWavelengthNm(double lambdaNm)
{
   return 2 * std::floor(lambdaNm / 2 + 0.5);
}

void SetScopePsfKernelDiskCacheDir(const std::string& dir)
{
   scope::DefaultContext().State().kernels->SetDiskDir(dir);
}

void SetScopePsfRequestHook(ScopePsfHook hook)
{
   scope::ContextState& ctx = scope::DefaultContext().State();
   std::lock_guard<std::mutex> g(ctx.psfHookMutex);
   ctx.psfHook = std::move(hook);
}

bool ScopeLabelState(const ScopeSpec& spec, int structure, bool pre, ScopeStateReadout& out, std::string& err)
{
   ScopeSetup S;
   out = ScopeStateReadout();
   if (!MakeScopeSetup(spec, S, err))
      return false;
   if (structure < 0 || structure >= static_cast<int>(S.labels.size()))
   {
      err = "no such structure";
      return false;
   }
   const LabelPhysics& L = S.labels[static_cast<size_t>(structure)];
   const StatePhysics& st = pre ? L.pre : L.main;
   out.emits = st.emits;
   out.detectedFraction = st.detectedFraction;
   out.lambdaNm = st.lambdaNm;
   out.detectedPerSec = st.detectedPerSec;
   out.onSecNow = L.onSecNow;
   return true;
}

bool ScopeZernike(const ScopeSpec& spec, std::vector<double>& z, std::string& err)
{
   const std::vector<std::string>& presets = ZernikePresetNames();
   const int preset = static_cast<int>(ScopeSpecGet(spec, "psf-zernike-preset"));
   if (preset < 0 || preset >= static_cast<int>(presets.size()))
   {
      err = "psf-zernike-preset " + std::to_string(preset) + " out of range (0-" +
            std::to_string(presets.size() - 1) + ")";
      return false;
   }
   const ZernikeCoefficients p = ZernikePresetCoefficients(presets[static_cast<size_t>(preset)]);
   z.assign(p.begin(), p.end());
   for (const auto& kv : spec)
   {
      const int j = ZernikeKeyIndex(kv.first);
      if (j >= 0)
         z[static_cast<size_t>(j)] = kv.second;
   }
   return true;
}

bool ScopePsfRequest(const ScopeSpec& spec, double wavelengthNm, PsfGeneratorRequest& req, std::string& err)
{
   auto O = [&](const char* n) { return ScopeSpecGet(spec, n); };
   const int model = static_cast<int>(O("psf-model"));
   if (model == 0)
      return false;
   if (model == 1 || model == 2)
   {
      ScopePsfHook hook;
      {
         scope::ContextState& ctx = scope::DefaultContext().State();
         std::lock_guard<std::mutex> g(ctx.psfHookMutex);
         hook = ctx.psfHook;
      }
      if (hook)
      {
         if (hook(spec, wavelengthNm, req))
            return true;
         err = "psf-model " + std::to_string(model) + ": the host could not build the request";
         return false;
      }
   }
   if (model != 3)
   {
      err = "psf-model " + std::to_string(model) +
            ": only 0 (Gaussian) and 3 (GibsonLanniZernike) run here; RichardsWolf/GibsonLanni need the adapter's JVM";
      return false;
   }
   // As the camera's BuildPsfGeneratorRequest.
   req = PsfGeneratorRequest();
   req.model = PsfModelKind::GibsonLanniZernike;
   req.wavelengthNm = wavelengthNm;
   req.na = O("na");
   req.immersionIndex = O("immersion-index");
   req.pixelSizeNm = O("pixel-nm");
   req.oversampling = CappedPsfOversampling(static_cast<int>(std::min(16.0, std::max(1.0, O("psf-oversampling")))),
                                            req.pixelSizeNm, O("psf-max-sample-nm"));
   req.kernelHalfWidthPx =
      PsfKernelHalfWidthPx(std::min(20000.0, std::max(100.0, O("psf-kernel-half-width-nm"))), req.pixelSizeNm,
                           req.wavelengthNm, req.na);
   const double zStepUm = std::max(O("psf-z-step-um"), 0.001);
   req.nz = static_cast<int>(std::lround(std::max(0.0, O("psf-z-range-um")) / zStepUm)) + 1;
   req.zStepNm = zStepUm * 1000.0;
   req.sampleIndex = O("psf-sample-index");
   req.workingDistanceUm = O("psf-working-distance-um");
   req.sampleDepthNm = O("psf-sample-depth-nm");
   req.pupilSamples = static_cast<int>(std::max(0.0, O("psf-pupil-samples")));
   std::vector<double> zv;
   if (!ScopeZernike(spec, zv, err))
      return false;
   ZernikeCoefficients z{};
   std::copy(zv.begin(), zv.end(), z.begin());
   req.zernikeCoefficients = FormatZernikeCoefficients(z, ',');
   req.maskType = O("psf-mask") == 1 ? PsfMaskType::DoubleHelix : PsfMaskType::None;
   req.maskModes = static_cast<int>(std::min(8.0, std::max(2.0, O("psf-mask-modes"))));
   req.maskWaist = O("psf-mask-waist");
   req.interpMode = static_cast<PsfInterpMode>(static_cast<int>(std::min(3.0, std::max(0.0, O("psf-interp")))));
   return true;
}

// The beads' PSF request: the molecules' (ScopePsfRequest) over the beads' own z span, fid-psf-z-range-um, in a
// window of at most kFiducialKernelHalfWidthNm (the halo beyond; false with no error: the Gaussian).
bool FiducialPsfRequest(const ScopeSpec& spec, double wavelengthNm, PsfGeneratorRequest& req, std::string& err)
{
   if (!ScopePsfRequest(spec, wavelengthNm, req, err))
      return false;
   if (req.zStepNm > 0)
      req.nz = static_cast<int>(std::lround(std::max(0.0, ScopeSpecGet(spec, "fid-psf-z-range-um")) * 1000.0 / req.zStepNm)) + 1;
   req.kernelHalfWidthPx = std::min(req.kernelHalfWidthPx, PsfKernelHalfWidthPx(kFiducialKernelHalfWidthNm, req.pixelSizeNm,
                                                                                req.wavelengthNm, req.na));
   return true;
}

bool ScopePsfKernel(const ScopeSpec& spec, double wavelengthNm, PsfKernelCache& cache, std::string& err)
{
   cache = PsfKernelCache();
   PsfGeneratorRequest req;
   err.clear();
   if (!ScopePsfRequest(spec, wavelengthNm, req, err))
      return err.empty(); // Gaussian: no kernel, not an error
   return ComputePsfKernelCache(*scope::DefaultContext().State().kernels, req, cache, err);
}

// The CSLM pinhole (2026-11-29, spec/ALGORITHM.md "CSLM pinhole"): its radius in the sample, um (0: none), for light of
// wavelength lambdaNm: half of au x 1.22 lambda / NA.
double ScopePinholeRadiusUm(const ScopeSpec& spec, double lambdaNm)
{
   const double au = ScopeSpecGet(spec, "cslm-pinhole-au");
   if (!(au > 0) || !SimTypeIsScan(static_cast<int>(ScopeSpecGet(spec, "sim-type"))))
      return 0.0;
   return 0.5 * au * 1.22 * lambdaNm / 1000.0 / std::max(1e-6, ScopeSpecGet(spec, "na"));
}

double ScopeRescan(const ScopeSpec& spec)
{
   if (!(ScopePinholeRadiusUm(spec, 600) > 0))
      return 1.0;
   return std::min(5.0, std::max(0.25, ScopeSpecGet(spec, "cslm-rescan")));
}


double GaussianSigmaPx(double lambdaNm, double na, double pixelNm)
{
   return std::min(std::max(0.21 * lambdaNm / std::max(0.01, na) / pixelNm, 0.3), 20.0);
}

bool ScopePreviewState(const ScopeSpec& spec, ScopeStateReadout& out, std::string& err)
{
   ScopeSetup S;
   out = ScopeStateReadout();
   if (!MakeScopeSetup(spec, S, err))
      return false;
   for (int s = 0; s < static_cast<int>(S.labels.size()); ++s)
   {
      const LabelPhysics& L = S.labels[static_cast<size_t>(s)];
      const StatePhysics* st = L.main.emits ? &L.main : L.pre.emits ? &L.pre : nullptr;
      if (L.off || !st)
         continue;
      out.emits = true;
      out.detectedFraction = st->detectedFraction;
      out.lambdaNm = st->lambdaNm;
      out.detectedPerSec = st->detectedPerSec;
      out.onSecNow = L.onSecNow;
      return true;
   }
   return true;
}

bool MakeScopePsfPreview(const ScopeSpec& spec, ScopePsfPreview& out, std::string& err)
{
   ScopeStateReadout st;
   if (!ScopePreviewState(spec, st, err))
      return false;
   out = ScopePsfPreview();
   out.lambdaNm = KernelWavelengthNm(st.emits ? st.lambdaNm : 670.0);
   PsfKernelCache cache;
   if (!ScopePsfKernel(spec, out.lambdaNm, cache, err))
      return false;
   if (cache.valid)
   {
      out.oversampling = std::max(1, cache.oversampling);
      out.size = cache.sizeOversampled;
      out.nz = cache.nz;
      out.zStepNm = cache.zStepNm;
      const int camRad = cache.halfWidthOversampled / out.oversampling;
      const int n = 2 * camRad + 1;
      out.camSize = n;
      const size_t P = static_cast<size_t>(out.size) * out.size, C = static_cast<size_t>(n) * n;
      out.planes.resize(P * out.nz);
      out.cams.assign(C * out.nz, 0.0f);
      std::vector<float> img;
      for (int z = 0; z < out.nz; ++z)
      {
         std::copy(cache.Planes()[static_cast<size_t>(z)].begin(), cache.Planes()[static_cast<size_t>(z)].end(),
                   out.planes.begin() + static_cast<std::ptrdiff_t>(P * z));
         img.assign(C, 0.0f);
         SplatPlan plan;
         if (PlanSplat(cache, z, camRad, camRad, 1.0, cache.interpMode, plan))
            SplatRows(img, static_cast<unsigned>(n), static_cast<unsigned>(n), 0, n, cache, plan, 1.0);
         std::copy(img.begin(), img.end(), out.cams.begin() + static_cast<std::ptrdiff_t>(C * z));
      }
      return true;
   }
   // Gaussian: no defocus, one plane.
   const double sigma = GaussianSigmaPx(out.lambdaNm, ScopeSpecGet(spec, "na"), ScopeSpecGet(spec, "pixel-nm"));
   const int os = CappedPsfOversampling(static_cast<int>(std::min(16.0, std::max(1.0, ScopeSpecGet(spec, "psf-oversampling")))),
                                        ScopeSpecGet(spec, "pixel-nm"), ScopeSpecGet(spec, "psf-max-sample-nm"));
   const int camRad = static_cast<int>(std::ceil(4 * sigma)) + 1, n = 2 * camRad + 1;
   out.gaussian = true;
   out.oversampling = os;
   out.size = n * os;
   out.nz = 1;
   out.camSize = n;
   out.planes.resize(static_cast<size_t>(out.size) * out.size);
   for (int y = 0; y < out.size; ++y)
      for (int x = 0; x < out.size; ++x)
      {
         const double dx = (x + 0.5) / os - 0.5 - camRad, dy = (y + 0.5) / os - 0.5 - camRad;
         out.planes[static_cast<size_t>(y) * out.size + x] = static_cast<float>(std::exp(-(dx * dx + dy * dy) / (2 * sigma * sigma)));
      }
   out.cams.assign(static_cast<size_t>(n) * n, 0.0f);
   RenderGaussianPSF(out.cams, static_cast<unsigned>(n), static_cast<unsigned>(n), camRad, camRad, sigma, 1.0);
   return true;
}

} // namespace sim
