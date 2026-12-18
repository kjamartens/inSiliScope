// SPDX-License-Identifier: BSD-3-Clause
// The test specimen's chrome as equivalent dyes: the densities that saturate the default camera under each slide
// light preset (solved once, from the default spec), and the components' photons under a light path.
// (Was in scope/Movie.cpp; a file of the orchestrator since 2026-12-10.)
#include "scope/Movie.h"
#include "scope/ScopeInternal.h"

#include "catalog/Catalog.h"
#include "catalog/SlideDyes.h"
#include "lightfield/LightPath.h"
#include "photons/SlideEmission.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace sim {

// The test specimen's chrome (spec/ALGORITHM.md "Test specimen"): the TetraSpeck components of the slide's Mix as
// equivalent dyes on its surface, sigma_c per um^2 each, chosen so that a large in-focus chrome area reaches the
// camera's full scale at kTtSaturationKWcm2 under each of the Slide-405/488/561/640 presets (their filters, that
// line alone) with the default camera, exposure and pixel: four presets, four components, least squares with no
// negative density (the user's choice, 2026-11-30: saturate at about 1.1 kW/cm^2). Solved once.
constexpr double kTtSaturationKWcm2 = 1.1;
constexpr double kTtEquivalentDyesPerUm2 = 1e4;   // core testtarget.h TT_DYES_PER_UM2
constexpr double kTtOneDyePerUm3MicroM = 1.0 / (6.02214076e23 * 1e-6 * 1e-15);

static bool TtMixRates(const LightPath& lp, std::vector<SlideComponent>& comps, std::string& err)
{
   SlideOptions so;   // Mix at one molecule per um^3, 1 um pixels: perPxUmSec = detected photons per dye per second
   so.dye = 0;
   so.thicknessUm = 1;
   so.concMicroM = kTtOneDyePerUm3MicroM;
   so.halfSec = 0;
   return SlidePhotophysics(so, lp, 1.0, comps, err);
}

static bool TestTargetDensities(std::map<std::string, double>& sigma, std::string& err)
{
   static std::once_flag once;
   static std::map<std::string, double> s_sigma;
   static std::string s_err;
   std::call_once(once, [] {
      const ScopeSpec base;
      auto O = [&](const char* n) { return ScopeSpecGet(base, n); };
      ScopeCamera cam;
      if (!MakeScopeCamera(base, cam, s_err))
         return;
      const double expSec = O("exposure-ms") / 1000.0, pxUm = O("pixel-nm") / 1000.0;
      const double fullAdu = std::pow(2.0, cam.bitDepth > 0 ? cam.bitDepth : 16.0) - 1.0;
      const double satPhotons = std::max(1.0, fullAdu - cam.offsetAdu) * cam.gainPhotonsPerAdu;
      const char* presets[4] = { "Slide-405", "Slide-488", "Slide-561", "Slide-640" };
      std::vector<std::string> ids;
      std::vector<std::map<std::string, double>> det(4);
      for (int pi = 0; pi < 4; ++pi)
      {
         const LightPresetData* q = FindLightPreset(presets[pi]);
         if (!q)
         {
            s_err = std::string("test specimen: no light preset ") + presets[pi];
            return;
         }
         ScopeSpec r = base;
         const std::vector<int>& lines = LaserLines();
         for (size_t l = 0; l < lines.size(); ++l)
            r["laser-" + std::to_string(lines[l])] = q->lasers[l] > 0 ? kTtSaturationKWcm2 : 0.0;
         r["ex-filter"] = IndexOf(ExcitationFilterIds(), q->excitationFilter ? q->excitationFilter : "None");
         r["dichroic"] = IndexOf(DichroicIds(), q->dichroic);
         r["em-filter"] = IndexOf(EmissionFilterIds(), q->emissionFilter);
         LightPath lp;
         if (!MakeScopeLightPath(r, cam, lp, s_err))
            return;
         std::vector<SlideComponent> comps;
         if (!TtMixRates(lp, comps, s_err))
            return;
         for (const SlideComponent& c : comps)
         {
            // (2026-12-18, the user's choice: solved on the photons at the sensor, not on the electrons the sensor
            // makes of them -- the chrome's light fills the range before the quantum efficiency.)
            det[static_cast<size_t>(pi)][c.id] = c.qe > 0 ? c.perPxUmSec / c.qe : c.perPxUmSec;
            if (std::find(ids.begin(), ids.end(), c.id) == ids.end())
               ids.push_back(c.id);
         }
      }
      // Least squares over the presets ((A^T A) y = A^T b, A[p][c] = pixel area x exposure x the rate at the sensor), a
      // component that comes out negative set to 0 and the rest solved again.
      const size_t nc = ids.size();
      std::vector<bool> on(nc, true);
      std::vector<double> x(nc, 0.0);
      for (size_t round = 0; round <= nc; ++round)
      {
         std::vector<size_t> col;
         for (size_t c = 0; c < nc; ++c)
            if (on[c])
               col.push_back(c);
         const size_t m = col.size();
         std::vector<double> A(m * m, 0.0), b(m, 0.0);
         for (int pi = 0; pi < 4; ++pi)
         {
            std::vector<double> row(m);
            for (size_t j = 0; j < m; ++j)
            {
               auto it = det[static_cast<size_t>(pi)].find(ids[col[j]]);
               row[j] = it == det[static_cast<size_t>(pi)].end() ? 0.0 : it->second * pxUm * pxUm * expSec;
            }
            for (size_t i = 0; i < m; ++i)
            {
               b[i] += row[i] * satPhotons;
               for (size_t j = 0; j < m; ++j)
                  A[i * m + j] += row[i] * row[j];
            }
         }
         for (size_t k = 0; k < m; ++k)
         {
            size_t piv = k;
            for (size_t i = k + 1; i < m; ++i)
               if (std::fabs(A[i * m + k]) > std::fabs(A[piv * m + k]))
                  piv = i;
            for (size_t j = 0; j < m; ++j)
               std::swap(A[k * m + j], A[piv * m + j]);
            std::swap(b[k], b[piv]);
            if (!(std::fabs(A[k * m + k]) > 0))
               continue;
            for (size_t i = k + 1; i < m; ++i)
            {
               const double f = A[i * m + k] / A[k * m + k];
               for (size_t j = k; j < m; ++j)
                  A[i * m + j] -= f * A[k * m + j];
               b[i] -= f * b[k];
            }
         }
         std::vector<double> y(m, 0.0);
         for (size_t k = m; k-- > 0;)
         {
            double v = b[k];
            for (size_t j = k + 1; j < m; ++j)
               v -= A[k * m + j] * y[j];
            y[k] = std::fabs(A[k * m + k]) > 0 ? v / A[k * m + k] : 0.0;
         }
         bool neg = false;
         std::fill(x.begin(), x.end(), 0.0);
         for (size_t j = 0; j < m; ++j)
         {
            x[col[j]] = y[j];
            if (y[j] < 0)
            {
               on[col[j]] = false;
               neg = true;
            }
         }
         if (!neg)
            break;
      }
      for (size_t c = 0; c < nc; ++c)
         s_sigma[ids[c]] = std::max(0.0, x[c]);
   });
   if (!s_err.empty())
   {
      err = s_err;
      return false;
   }
   sigma = s_sigma;
   return true;
}

// The chrome's components under lp: perPxUmSec = detected photons per equivalent dye (the core's
// ISC_DENSITY_TT_CHROME unit, kTtEquivalentDyesPerUm2 per um^2) per second. The chrome does not bleach.
bool TestTargetPhotophysics(const LightPath& lp, std::vector<SlideComponent>& out, std::string& err)
{
   out.clear();
   std::map<std::string, double> sigma;
   if (!TestTargetDensities(sigma, err))
      return false;
   std::vector<SlideComponent> comps;
   if (!TtMixRates(lp, comps, err))
      return false;
   for (SlideComponent& c : comps)
   {
      auto it = sigma.find(c.id);
      const double sg = it == sigma.end() ? 0.0 : it->second;
      if (!(sg > 0))
         continue;
      c.perPxUmSec *= sg / kTtEquivalentDyesPerUm2;
      c.bleachPerSec = 0;
      out.push_back(c);
   }
   return true;
}

std::vector<std::pair<std::string, double>> ScopeTestTargetDensities()
{
   std::map<std::string, double> sigma;
   std::string err;
   std::vector<std::pair<std::string, double>> out;
   if (TestTargetDensities(sigma, err))
      for (const auto& kv : sigma)
         out.push_back(kv);
   return out;
}

} // namespace sim
