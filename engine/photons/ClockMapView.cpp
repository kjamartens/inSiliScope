// SPDX-License-Identifier: BSD-3-Clause
// The clock map's reading and encoding (ClockMap.h). (Was in LightHistory.cpp until 2026-12-09.)
#include "photons/ClockMapView.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <limits>
#include <map>

namespace sim {

// ---- the host's clock map ----

double MapGrid::At(double u, double w) const
{
   const double fx = (u - x0) / h, fy = (w - y0) / h;
   const double ix = std::floor(fx), iy = std::floor(fy);
   if (!(ix >= -1 && ix < nx && iy >= -1 && iy < ny))
      return 0.0;
   const int32_t i = static_cast<int32_t>(ix), j = static_cast<int32_t>(iy);
   const double tx = fx - ix, ty = fy - iy;
   auto node = [&](int32_t a, int32_t b) {
      return a < 0 || a >= nx || b < 0 || b >= ny ? 0.0 : v[static_cast<size_t>(b) * nx + static_cast<size_t>(a)];
   };
   const double v00 = node(i, j), v10 = node(i + 1, j), v01 = node(i, j + 1), v11 = node(i + 1, j + 1);
   const double a = v00 + (v10 - v00) * tx;
   const double b = v01 + (v11 - v01) * tx;
   return a + (b - a) * ty;
}

double MapDepth::At(double z) const
{
   const size_t n = v.size();
   if (!n)
      return 1.0;
   const double f = (z - z0) / dz;
   if (!(f > 0))
      return v[0];
   if (!(f < static_cast<double>(n - 1)))
      return v[n - 1];
   const double k = std::floor(f);
   const size_t i = static_cast<size_t>(k);
   return v[i] + (v[i + 1] - v[i]) * (f - k);
}

double ClockMapView::Term(const MapTerm& t, double x, double y, double z) const
{
   // The depth factor first: a term that is 0 at this height adds nothing, so its grid is not read (2026-11-29: of a
   // maps' ~25 planes per focus visited only the two whose tents hold z count; the sum is the same).
   const double d = t.depth >= 0 ? depths[static_cast<size_t>(t.depth)].At(z) : 1.0;
   if (d == 0.0)
      return 0.0;
   double g = 1.0;
   if (t.grid >= 0)
   {
      const double dz = z - t.zp;
      g = grids[static_cast<size_t>(t.grid)].At(x - t.ox - dz * t.sx, y - t.oy - dz * t.sy);
   }
   return t.scale * g * d;
}

double ClockMapView::Eval(const MapField& f, double x, double y, double z, double c) const
{
   double s0 = c;
   for (const MapTerm& t : f)
      s0 += Term(t, x, y, z);
   return s0;
}

void ClockMapView::EvalRow(const MapField& f, const double* xs, size_t n, double y, double z, double c, double* out) const
{
   for (size_t k = 0; k < n; ++k)
      out[k] = c;
   for (const MapTerm& t : f)
   {
      // Term(t, x, y, z) = t.scale * g * d, as there: d first, 0 adds nothing.
      const double d = t.depth >= 0 ? depths[static_cast<size_t>(t.depth)].At(z) : 1.0;
      if (d == 0.0)
      {
         for (size_t k = 0; k < n; ++k)
            out[k] += 0.0;
         continue;
      }
      if (t.grid < 0)
      {
         const double v = t.scale * 1.0 * d;
         for (size_t k = 0; k < n; ++k)
            out[k] += v;
         continue;
      }
      // MapGrid::At(u, w) with w's part once: the same numbers.
      const MapGrid& g = grids[static_cast<size_t>(t.grid)];
      const double dz = z - t.zp, w = y - t.oy - dz * t.sy;
      const double fy = (w - g.y0) / g.h, iy = std::floor(fy);
      const bool rowIn = iy >= -1 && iy < g.ny;
      const int32_t j = rowIn ? static_cast<int32_t>(iy) : 0;
      const double ty = fy - iy;
      const double* r0 = rowIn && j >= 0 && j < g.ny ? g.v.data() + static_cast<size_t>(j) * g.nx : nullptr;
      const double* r1 = rowIn && j + 1 >= 0 && j + 1 < g.ny ? g.v.data() + static_cast<size_t>(j + 1) * g.nx : nullptr;
      for (size_t k = 0; k < n; ++k)
      {
         double gv = 0.0;
         const double fx = (xs[k] - t.ox - dz * t.sx - g.x0) / g.h, ix = std::floor(fx);
         if (rowIn && ix >= -1 && ix < g.nx)
         {
            const int32_t i = static_cast<int32_t>(ix);
            const double tx = fx - ix;
            const bool c0 = i >= 0 && i < g.nx, c1 = i + 1 >= 0 && i + 1 < g.nx;
            const double v00 = r0 && c0 ? r0[i] : 0.0, v10 = r0 && c1 ? r0[i + 1] : 0.0;
            const double v01 = r1 && c0 ? r1[i] : 0.0, v11 = r1 && c1 ? r1[i + 1] : 0.0;
            const double a = v00 + (v10 - v00) * tx;
            const double b = v01 + (v11 - v01) * tx;
            gv = a + (b - a) * ty;
         }
         out[k] += t.scale * gv * d;
      }
   }
}

double ClockMapView::Clock(int st, double x, double y, double z) const
{
   const MapClock& c = s[static_cast<size_t>(st)];
   return Eval(c.total, x, y, z, c.totalC);
}

double ClockMapView::Rate(int st, double x, double y, double z) const
{
   const MapClock& c = s[static_cast<size_t>(st)];
   return Eval(c.rate, x, y, z, c.rateC);
}

double ClockMapView::ClockAt(int st, double x, double y, double z, double t) const
{
   const MapClock& c = s[static_cast<size_t>(st)];
   return Clock(st, x, y, z) + Rate(st, x, y, z) * (t - c.tOpen);
}

MapClock ClockMapView::SliceAt(int st, double z) const
{
   MapClock c = s[static_cast<size_t>(st)];
   auto cut = [&](MapField& f) {
      f.erase(std::remove_if(f.begin(), f.end(), [&](const MapTerm& t) {
                 return t.depth >= 0 && depths[static_cast<size_t>(t.depth)].At(z) == 0.0;
              }), f.end());
   };
   cut(c.total);
   cut(c.rate);
   cut(c.bleachTotal);
   cut(c.bleachRate);
   for (MapField& f : c.bound)
      cut(f);
   for (MapStep& p : c.steps)
      cut(p.field);
   return c;
}

double ClockMapView::Hazard(int st, double x, double y, double z, double t) const
{
   return HazardOf(s[static_cast<size_t>(st)], x, y, z, t);
}

double ClockMapView::HazardOf(const MapClock& c, double x, double y, double z, double t) const
{
   double H = 0;
   for (const MapStep& p : c.steps)
   {
      if (!(t > p.t0))
         break;
      const double inc = Eval(p.field, x, y, z, p.c);
      H += t >= p.t1 ? inc : inc * ((t - p.t0) / (p.t1 - p.t0));
   }
   if (t > c.tOpen)
      H += Eval(c.rate, x, y, z, c.rateC) * (t - c.tOpen);
   return H;
}

void ClockMapView::Encode()
{
   std::vector<double>& b = buffer;
   b.clear();
   b.push_back(ISC_CLOCK_MAP_FORMAT);
   b.push_back(static_cast<double>(grids.size()));
   b.push_back(static_cast<double>(depths.size()));
   for (const MapGrid& g : grids)
   {
      b.push_back(g.x0);
      b.push_back(g.y0);
      b.push_back(g.h);
      b.push_back(g.nx);
      b.push_back(g.ny);
      b.insert(b.end(), g.v.begin(), g.v.end());
   }
   for (const MapDepth& d : depths)
   {
      b.push_back(d.z0);
      b.push_back(d.dz);
      b.push_back(static_cast<double>(d.v.size()));
      b.insert(b.end(), d.v.begin(), d.v.end());
   }
   auto field = [&](const MapField& f) {
      b.push_back(static_cast<double>(f.size()));
      for (const MapTerm& t : f)
      {
         const double v[ISC_CLOCK_TERM] = { static_cast<double>(t.grid), static_cast<double>(t.depth), t.ox, t.oy, t.zp,
                                            t.sx, t.sy, t.scale };
         b.insert(b.end(), v, v + ISC_CLOCK_TERM);
      }
   };
   for (const MapClock& c : s)
   {
      b.push_back(c.mode);
      b.push_back(static_cast<double>(c.epochs.size()));
      for (const MapEpoch& e : c.epochs)
      {
         b.push_back(e.tStart);
         b.insert(b.end(), e.kin, e.kin + ISC_KIN_COUNT);
      }
      b.push_back(static_cast<double>(c.bound.size()));
      for (const MapField& f : c.bound)
         field(f);
      field(c.total);
      b.push_back(c.totalC);
      field(c.rate);
      b.push_back(c.rateC);
      b.push_back(c.tOpen);
      b.push_back(static_cast<double>(c.steps.size()));
      for (const MapStep& p : c.steps)
      {
         b.push_back(p.t0);
         b.push_back(p.t1);
         b.push_back(p.c);
         field(p.field);
      }
      field(c.bleachTotal);
      field(c.bleachRate);
   }
}

} // namespace sim
