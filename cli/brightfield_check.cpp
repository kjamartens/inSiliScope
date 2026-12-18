// ctest brightfield: the BrightField engine (engine/scope/BrightfieldRender.*)
// against weak-phase-grating theory (thin and multislice), the empty field,
// and on the real world: energy, determinism (serial = parallel), caching.
//
// LICENSE: BSD-3-Clause (see LICENSE at the repository root)

#include "test_field.h"
#include "scope/BrightfieldRender.h"
#include "motion/Drift.h"
#include "sample/Sample.h"
#include "base/Parallel.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using namespace sim;

namespace {

int g_failures = 0;
const double kPi = 3.14159265358979323846;

void Check(bool ok, const char* what)
{
   std::printf("%s  %s\n", ok ? "ok  " : "FAIL", what);
   if (!ok)
      g_failures++;
}

BrightfieldSpec GratingSpec()
{
   BrightfieldSpec s;
   s.width = s.height = 96;
   s.pixelUm = 0.1;
   s.upscale = 1;
   s.marginUm = 0.5;
   s.condenserNa = 0.0; // coherent, on axis
   s.sources = 1;
   s.na = 1.4;
   return s;
}

// A weak phase grating along x, total phase eps cos(g x), split over S
// slices of zTop / S. Image amplitude of cos(g x) against the first-order
// (Born) multislice prediction -2 (eps/S) sum_k sin(dkz (z_k - focus)).
void Grating(int S, double eps, double focus, double& got, double& want, double& dc)
{
   const BrightfieldSpec spec = GratingSpec();
   unsigned nx, ny, m0;
   BrightfieldScene::GridFor(spec, nx, ny, m0);
   const double pitch = spec.pixelUm, Lx = nx * pitch;
   const int m = static_cast<int>(std::lround(Lx / 1.0)); // ~1 um period
   const double g = 2 * kPi * m / Lx;
   const double zTop = 1.0, dz = zTop / S;
   std::vector<float> phase(static_cast<size_t>(nx) * ny * S);
   for (int k = 0; k < S; ++k)
      for (unsigned y = 0; y < ny; ++y)
         for (unsigned x = 0; x < nx; ++x)
            phase[(static_cast<size_t>(k) * ny + y) * nx + x] = static_cast<float>(eps / S * std::cos(g * x * pitch));
   BrightfieldScene scene;
   std::string err;
   std::vector<float> img;
   if (!scene.UpdateFromPhase(spec, S, zTop, phase, err) || !scene.Image(focus, img, err))
   {
      std::printf("  %s\n", err.c_str());
      got = want = dc = 1e9;
      return;
   }
   const double k0 = 2 * kPi / (spec.wavelengthNm * 1e-3), km = k0 * spec.nMedium;
   const double dkz = std::sqrt(km * km - g * g) - km;
   want = 0;
   for (int k = 0; k < S; ++k)
      want += -2 * (eps / S) * std::sin(dkz * ((k + 0.5) * dz - focus));
   double c = 0, cc = 0, mean = 0;
   for (unsigned j = 0; j < spec.height; ++j)
      for (unsigned i = 0; i < spec.width; ++i)
      {
         const double v = img[static_cast<size_t>(j) * spec.width + i];
         const double w = std::cos(g * (m0 + i) * pitch);
         c += (v - 1) * w;
         cc += w * w;
         mean += v;
      }
   got = c / cc;
   dc = mean / (static_cast<double>(spec.width) * spec.height);
}

SampleSettings World(double occupancy)
{
   SampleSettings cf;
   cf.seed = 42u ^ 0x43454C4Cu;
   cf.params = testfield::Params();   // (the field the checks were written on)
   cf.params.push_back({ "density", occupancy });
   return cf;
}

BrightfieldSpec FieldSpec(int quality)
{
   BrightfieldSpec s;
   s.width = s.height = 128;
   s.pixelUm = 0.1;
   s.originXUm = 32 - 6.4;   // centred on a cell of World()'s seed (nucleus and edge in view)
   s.originYUm = 11 - 6.4;
   s.quality = quality;
   return s;
}

} // namespace

int main()
{
   std::setvbuf(stdout, nullptr, _IONBF, 0);   // progress shows as it runs (ctest, pipes)
   // Thin, coherent weak phase grating: contrast 2 eps sin(dkz d) with sign.
   {
      const double eps = 0.02;
      double worst = 0, inFocus = 1, dcErr = 0;
      for (double f : { 0.5, -0.5, 1.5, 2.5, -2.0 })
      {
         double got, want, dc;
         Grating(1, eps, f, got, want, dc);
         std::printf("      thin grating focus %+.1f: amplitude %+.5f, theory %+.5f\n", f, got, want);
         worst = std::max(worst, std::fabs(got - want));
         dcErr = std::max(dcErr, std::fabs(dc - 1));
         if (f == 0.5)
            inFocus = std::fabs(got);
      }
      Check(worst < 0.03 * 2 * eps + 2e-4, "thin weak phase grating = theory (sign and size, 3%)");
      Check(inFocus < 1e-4, "thin weak phase grating in focus: no contrast");
      Check(dcErr < 1e-3, "weak phase grating: mean intensity 1");
   }
   // Multislice: the slices' scattered waves add with their heights.
   {
      const double eps = 0.02;
      double worst = 0;
      for (double f : { 0.0, 2.0, -1.5 })
      {
         double got, want, dc;
         Grating(8, eps, f, got, want, dc);
         std::printf("      8-slice grating focus %+.1f: amplitude %+.5f, theory %+.5f\n", f, got, want);
         worst = std::max(worst, std::fabs(got - want));
      }
      Check(worst < 0.03 * 2 * eps + 2e-4, "8-slice weak phase grating = first-order multislice theory (3%)");
   }

   // The empty field: no cells, partially coherent: exactly 1 everywhere.
   {
      SampleSource src;
      std::string err;
      const bool cfgOk = src.Configure(World(0.0), err);
      BrightfieldScene scene;
      std::vector<float> img;
      double worst = 0;
      bool ok = cfgOk && scene.Update(src, FieldSpec(3), 1, err);
      for (double f : { 0.0, 3.0 })
      {
         ok = ok && scene.Image(f, img, err);
         for (float v : img)
            worst = std::max(worst, std::fabs(v - 1.0));
      }
      if (!ok)
         std::printf("  %s\n", err.c_str());
      Check(ok && worst < 1e-4, "empty field: transmitted intensity 1 at every pixel and focus");
   }

   // The real world (cells around the origin), every exposed quality level (1-4).
   {
      SampleSource src;
      std::string err;
      bool ok = src.Configure(World(0.33), err);
      for (int q = 1; q <= 4 && ok; ++q)
      {
         BrightfieldScene a;
         std::vector<float> img, again;
         ok = a.Update(src, FieldSpec(q), 1, err) && a.Image(0.5, img, err);
         if (!ok)
            break;
         double mean = 0, lo = 1e9, hi = -1e9;
         for (float v : img)
         {
            mean += v;
            lo = std::min(lo, static_cast<double>(v));
            hi = std::max(hi, static_cast<double>(v));
         }
         mean /= img.size();
         std::printf("      quality %d: grid %ux%u, %d sources, %d slices, setup %.0f ms, image %.0f ms, mean %.4f, "
                     "range [%.3f, %.3f]\n",
                     q, a.GridNx(), a.GridNy(), a.Sources(), a.Slices(), a.SetupMs(), a.LastImageMs(), mean, lo, hi);
         Check(std::fabs(mean - 1) < 0.03 && hi - lo > 0.02, "cells: mean intensity ~1 (energy), visible contrast");
         if (q == 3)
         {
            // Serial (inside a ParallelFor worker nothing nests) = parallel.
            BrightfieldScene b;
            ++ParallelDepth();
            ok = b.Update(src, FieldSpec(q), 1, err) && b.Image(0.5, again, err);
            --ParallelDepth();
            Check(ok && again == img, "serial = parallel, bit for bit");
            const auto t0 = std::chrono::steady_clock::now();
            ok = ok && a.Update(src, FieldSpec(q), 1, err) && a.Image(0.5, again, err);
            const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            std::printf("      same spec and focus again: %.1f ms\n", ms);
            Check(ok && again == img, "same spec and focus: the same image");
            ok = ok && a.Image(-1.0, again, err);
            Check(ok && again != img, "a focus change changes the image");
            // The worker split (BrightfieldMovie, the viewer): a scene with the
            // per-source propagation deferred, its sources' images one by one,
            // a scene built from the first scene's phase screens alone, and
            // the image assembled from the sources' images: all bit for bit.
            BrightfieldScene d, e;
            ok = ok && d.Update(src, FieldSpec(q), 1, true, err);
            ok = ok && e.UpdateFromPhase(FieldSpec(q), a.Slices(), a.ZTopUm(), a.ObjectZUm(), a.Phase(), a.Atten(), true, err);
            const size_t P = img.size();
            std::vector<float> slotsD(P * static_cast<size_t>(a.Sources())), slotsE(slotsD.size()), one;
            for (int s = 0; ok && s < a.Sources(); ++s)
            {
               ok = d.SourceImageAt(0.5, s, one, err) && one.size() == P;
               if (ok) std::copy(one.begin(), one.end(), slotsD.begin() + static_cast<size_t>(s) * P);
               ok = ok && e.SourceImageAt(0.5, s, one, err) && one.size() == P;
               if (ok) std::copy(one.begin(), one.end(), slotsE.begin() + static_cast<size_t>(s) * P);
            }
            Check(ok && slotsD == slotsE, "worker split: a scene from the phase screens gives the same source images");
            ok = ok && d.SetImageFromSources(0.5, slotsE.data()) && d.Image(0.5, again, err);
            Check(ok && again == img, "worker split: the image assembled from the sources' images = the whole scene's, bit for bit");
         }
      }
      if (!ok)
         std::printf("  %s\n", err.c_str());
      Check(ok, "real world: every call succeeded");
   }

   // A drifting sample (TransmittedDriftFrames): the fine-grid image shifted in
   // its spectrum and interpolated on the focus grid, against scenes posed and
   // focused where the drift puts the sample.
   {
      SampleSource src;
      std::string err;
      bool ok = src.Configure(World(0.33), err);
      auto rms = [](const std::vector<float>& a, const std::vector<float>& b) {
         double e = 0, s = 0;
         for (size_t i = 0; i < a.size() && i < b.size(); ++i)
         {
            e += (static_cast<double>(a[i]) - b[i]) * (static_cast<double>(a[i]) - b[i]);
            s += (static_cast<double>(b[i]) - 1.0) * (static_cast<double>(b[i]) - 1.0);
         }
         return a.size() == b.size() && s > 0 ? std::sqrt(e / s) : 1e30;   // relative to the contrast
      };
      BrightfieldSpec sa = FieldSpec(3);
      sa.marginUm = sa.Resolved().marginUm + 0.4;
      BrightfieldScene A;
      ok = ok && A.Update(src, sa, 1, err);
      DriftBounds b;
      b.zLo = -40.0;
      b.zHi = 40.0;
      TransmittedDriftFrames frames;
      frames.Begin(b, std::vector<double>(1, 0.5));
      ok = ok && frames.Refresh(A, 0, err);
      std::vector<float> img, ref;
      DriftNm d0;
      frames.Image(A, 0, d0, img);
      ok = ok && A.Image(0.5, ref, err);
      const double e0 = rms(img, ref);
      std::printf("      drift 0: rms %.2e of the contrast\n", e0);
      Check(ok && e0 < 1e-4, "drift: zero shift, grid focus = the image");
      // Whole grid cells: the moved scene samples the same specimen points.
      double eInt = 0, eSub = 0;
      const double shifts[3][3] = { { 100.0, -200.0, 0 }, { -300.0, 100.0, 0 }, { 37.0, -81.0, 1 } };
      for (const auto& s : shifts)
      {
         DriftNm d;
         d.x = s[0];
         d.y = s[1];
         frames.Image(A, 0, d, img);
         BrightfieldSpec sb = sa;
         sb.originXUm -= d.x / 1000.0;
         sb.originYUm -= d.y / 1000.0;
         BrightfieldScene B;
         ok = ok && B.Update(src, sb, 1, err) && B.Image(0.5, ref, err);
         const double e = rms(img, ref);
         std::printf("      drift (%g, %g) nm: rms %.2e of the contrast\n", d.x, d.y, e);
         (s[2] ? eSub : eInt) = std::max(s[2] ? eSub : eInt, e);
      }
      // Whole cells: what is left is the margin taper, which moves with a posed
      // scene's grid. A sub-cell pose also samples the specimen elsewhere on
      // the grid (thin microtubules, edges): the posed scene differs by its own
      // discretisation, which the shifted image does not have (printed only).
      Check(ok && eInt < 5e-3, "drift: whole-cell shift = the scene posed at -d (to its margin taper)");
      (void)eSub;
      double eZ = 0;
      for (double dz : { -35.0, 15.0, 26.3 })
      {
         DriftNm d;
         d.z = dz;
         frames.Image(A, 0, d, img);
         ok = ok && A.Image(0.5 - dz / 1000.0, ref, err);
         const double e = rms(img, ref);
         std::printf("      drift dz %g nm: rms %.2e of the contrast\n", dz, e);
         eZ = std::max(eZ, e);
      }
      Check(ok && eZ < 1e-3, "drift: focus-grid interpolation = the exact focus");
      if (!ok)
         std::printf("  %s\n", err.c_str());
   }

   std::printf(g_failures ? "\n%d check(s) FAILED\n" : "\nall brightfield checks passed\n", g_failures);
   return g_failures ? 1 : 0;
}
