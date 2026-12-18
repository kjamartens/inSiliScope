// SPDX-License-Identifier: BSD-3-Clause
// The light field's C ABI (include/insiliscope/lightfield.h): an Excitation behind an opaque handle.
#include "insiliscope/lightfield.h"

#include "lightfield/Excitation.h"
#include "lightfield/SimPattern.h"

#include <cmath>
#include <cstring>
#include <string>

using namespace sim;

struct IscLightfield
{
   ExcitationSpec spec;
   int pattern = SIM_OFF, polarization = SIM_POL_S;
   double centreAmp = 1, lineNm = 640;
   Excitation light;
   bool dirty = true;
   std::string error;

   IscLightfield()
   {
      spec.profile = ILLUM_GAUSSIAN;
      spec.fwhmPct = 100;
      spec.fovSpanUm = 12.8;
   }
   // The excitation of the settings as they are now.
   Excitation& Light()
   {
      if (dirty)
      {
         ExcitationSpec s = spec;
         s.lambdaRefNm = lineNm;
         s.lineNm = { lineNm };
         if (pattern != SIM_OFF)
            s.beams = MakeBeams(pattern, s.bfp, polarization, centreAmp);
         light.Make(s);
         dirty = false;
      }
      return light;
   }
   ExcitationShares Shares() const { return { { lineNm, 1.0 } }; }
};

extern "C" {

int32_t isc_lightfield_abi_version(void) { return ISC_LIGHTFIELD_ABI_VERSION; }

IscLightfield* isc_lightfield_new(void)
{
   try
   {
      return new IscLightfield();
   }
   catch (...)
   {
      return nullptr;
   }
}

void isc_lightfield_free(IscLightfield* l) { delete l; }

const char* isc_lightfield_error(const IscLightfield* l) { return l ? l->error.c_str() : "no handle"; }

int32_t isc_lightfield_set(IscLightfield* l, const char* name, double v)
{
   if (!l || !name)
      return -1;
   try
   {
      l->error.clear();
      const std::string k = name;
      const auto bad = [&](const char* why) {
         l->error = k + ": " + why;
         return -1;
      };
      if (!std::isfinite(v))
         return bad("not a finite number");
      if (k == "profile")
      {
         if (v < 0 || v > 2 || v != std::floor(v))
            return bad("0 Flat, 1 Gaussian or 2 FlatTop");
         l->spec.profile = static_cast<int>(v);
      }
      else if (k == "fwhm-um")
      {
         if (!(v > 0))
            return bad("must be above 0");
         l->spec.fwhmPct = 100;
         l->spec.fovSpanUm = v;
      }
      else if (k == "bfp")
      {
         if (v < 0)
            return bad("must be 0 or more");
         l->spec.bfp = v;
      }
      else if (k == "na" || k == "n-immersion" || k == "n-medium" || k == "wavelength-nm" || k == "f-objective-um")
      {
         if (!(v > 0))
            return bad("must be above 0");
         (k == "na" ? l->spec.na : k == "n-immersion" ? l->spec.nImm : k == "n-medium" ? l->spec.nMed
                                                     : k == "wavelength-nm" ? l->lineNm : l->spec.fObjUm) = v;
      }
      else if (k == "pivot-um")
         l->spec.pivotUm = v;
      else if (k == "pattern")
      {
         if (v < 0 || v > SIM_LATTICE_3D || v != std::floor(v))
            return bad("0 Off, 1 SIM2D, 2 SIM3D, 3 LatticeSIM2D or 4 LatticeSIM3D");
         l->pattern = static_cast<int>(v);
      }
      else if (k == "polarization")
      {
         if (v < 0 || v > SIM_POL_UNPOLARIZED || v != std::floor(v))
            return bad("0 S, 1 P, 2 Circular, 3 LinearX or 4 Unpolarized");
         l->polarization = static_cast<int>(v);
      }
      else if (k == "centre-amp")
         l->centreAmp = v;
      else if (k == "frame")
      {
         if (v < 0 || v != std::floor(v))
            return bad("a whole number, 0 or more");
         l->spec.frame = static_cast<long long>(v);
      }
      else if (k == "anchor-focus")
         l->spec.anchorFocus = v != 0;
      else
         return bad("no such setting");
      l->dirty = true;
      return 0;
   }
   catch (...)
   {
      return -1;
   }
}

int32_t isc_lightfield_info(IscLightfield* l, double* out, int32_t cap)
{
   if (!l || !out || cap < ISC_LIGHTFIELD_INFO)
      return -1;
   try
   {
      l->error.clear();
      const Excitation& e = l->Light();
      out[0] = e.Regime();
      out[1] = e.U();
      out[2] = e.UMax();
      out[3] = e.F();
      out[4] = e.Tirf() ? e.ComponentDecayUm(0, l->lineNm) : 0.0;
      out[5] = e.Period();
      const std::vector<double> periods = e.PeriodsUm(l->lineNm);
      out[6] = periods.empty() ? 0.0 : periods[0];
      return ISC_LIGHTFIELD_INFO;
   }
   catch (const std::exception& x)
   {
      l->error = x.what();
      return -1;
   }
   catch (...)
   {
      l->error = "failed";
      return -1;
   }
}

int32_t isc_lightfield_at(IscLightfield* l, const double* xyz, int32_t n, int32_t mean, double* out)
{
   if (!l || n < 0 || (n > 0 && (!xyz || !out)))
      return -1;
   try
   {
      l->error.clear();
      const Excitation& e = l->Light();
      const ExcitationShares sh = l->Shares();
      for (int32_t i = 0; i < n; ++i)
         out[i] = mean ? e.MeanAt(xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2], sh)
                       : e.At(xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2], sh);
      return n;
   }
   catch (const std::exception& x)
   {
      l->error = x.what();
      return -1;
   }
   catch (...)
   {
      l->error = "failed";
      return -1;
   }
}

int32_t isc_lightfield_section(IscLightfield* l, int32_t plane, double u0, double u1, int32_t nu, double v0, double v1,
                               int32_t nv, double at, int32_t mean, float* out, int32_t cap)
{
   if (!l)
      return -1;
   if (!out || nu < 1 || nv < 1 || (plane != 0 && plane != 1) || static_cast<long long>(nu) * nv > cap)
   {
      l->error = "section: plane 0 or 1, nu and nv at least 1, cap at least nu x nv";
      return -1;
   }
   try
   {
      l->error.clear();
      const Excitation& e = l->Light();
      const ExcitationShares sh = l->Shares();
      for (int32_t j = 0; j < nv; ++j)
      {
         const double v = nv > 1 ? v0 + (v1 - v0) * j / (nv - 1) : v0;
         for (int32_t i = 0; i < nu; ++i)
         {
            const double u = nu > 1 ? u0 + (u1 - u0) * i / (nu - 1) : u0;
            const double x = u, y = plane == 0 ? v : at, z = plane == 0 ? at : v;
            out[static_cast<size_t>(j) * nu + i] = static_cast<float>(mean ? e.MeanAt(x, y, z, sh) : e.At(x, y, z, sh));
         }
      }
      return nu * nv;
   }
   catch (const std::exception& x)
   {
      l->error = x.what();
      return -1;
   }
   catch (...)
   {
      l->error = "failed";
      return -1;
   }
}

} // extern "C"
