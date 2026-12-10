// SPDX-License-Identifier: BSD-3-Clause
// The sample's geometry around the field of view as JSON (ScopeGeometryJson): cells, nuclei, microtubules, pores,
// nanorulers, beads, the test specimen -- for the overview figures and the cli's --geometry-json.
// (Was in ScopeMovie.cpp; a file of the orchestrator since 2026-12-10.)
#include "scope/ScopeMovie.h"
#include "scope/ScopeInternal.h"

#include "scope/Setup.h"
#include "scope/Cache.h"
#include "sample/Sample.h"

#include "insiliscope/insiliscope.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <mutex>
#include <string>
#include <vector>

namespace sim {

namespace {

void AppendNum(std::string& s, double v)
{
   char b[32];
   std::snprintf(b, sizeof b, "%.4f", v);
   s += b;
}

} // namespace

bool ScopeGeometryJson(const ScopeSpec& spec, double sizeUm, bool detail, std::string& json, std::string& err)
{
   ScopeSetup S;
   if (!MakeScopeSetup(spec, S, err))
      return false;
   SampleSource source;
   if (!source.Configure(S.cf, err))
      return false;
   IscWorld* w = source.World();
   const double cx = ScopeSpecGet(spec, "x"), cy = ScopeSpecGet(spec, "y"), h = std::max(0.1, sizeUm) / 2;
   const double x0 = cx - h, y0 = cy - h, x1 = cx + h, y1 = cy + h;
   std::vector<double> cells(static_cast<size_t>(ISC_CELL_STRIDE) * 256);
   int32_t n = isc_cells_in_window(w, x0, y0, x1, y1, cells.data(), 256);
   if (n > 256)
   {
      cells.resize(static_cast<size_t>(ISC_CELL_STRIDE) * n);
      n = isc_cells_in_window(w, x0, y0, x1, y1, cells.data(), n);
   }
   if (n < 0)
   {
      err = "cell query failed";
      return false;
   }
   json.clear();
   json += "{\"specimen\":" + std::to_string(ScopeSpecimen(spec)) + ",\"x0\":";
   AppendNum(json, x0);
   json += ",\"y0\":";
   AppendNum(json, y0);
   json += ",\"x1\":";
   AppendNum(json, x1);
   json += ",\"y1\":";
   AppendNum(json, y1);
   json += ",\"cells\":[";
   std::vector<double> buf;
   std::vector<int32_t> lens;
   for (int32_t i = 0; i < n; ++i)
   {
      const double* c = cells.data() + static_cast<size_t>(i) * ISC_CELL_STRIDE;
      // cx, cy, x, y, packRot, rOuter, height, nucOffX, nucOffY, nucRot, nucLong, nucShort, nucHeight, nucZ
      const int32_t ccx = static_cast<int32_t>(c[0]), ccy = static_cast<int32_t>(c[1]);
      const double px = c[2], py = c[3], rot = c[4], cr = std::cos(rot), sr = std::sin(rot);
      auto toWorld = [&](double lx, double ly, double& wx, double& wy) {
         wx = px + lx * cr - ly * sr;
         wy = py + lx * sr + ly * cr;
      };
      double wx, wy;
      if (i)
         json += ',';
      json += "{\"x\":";
      AppendNum(json, px);
      json += ",\"y\":";
      AppendNum(json, py);
      json += ",\"height\":";
      AppendNum(json, c[6]);
      // Footprint outline.
      const int32_t no = isc_cell_outline(w, ccx, ccy, nullptr, 0);
      buf.assign(static_cast<size_t>(std::max(0, no)) * 2, 0.0);
      if (no > 0)
         isc_cell_outline(w, ccx, ccy, buf.data(), no);
      json += ",\"outline\":[";
      for (int32_t k = 0; k < no; ++k)
      {
         toWorld(buf[2 * k], buf[2 * k + 1], wx, wy);
         json += k ? ",[" : "[";
         AppendNum(json, wx);
         json += ',';
         AppendNum(json, wy);
         json += ']';
      }
      json += "],\"nucleus\":{\"x\":";
      toWorld(c[7], c[8], wx, wy);
      AppendNum(json, wx);
      json += ",\"y\":";
      AppendNum(json, wy);
      json += ",\"rot\":";
      AppendNum(json, c[9] + rot);
      json += ",\"long\":";
      AppendNum(json, c[10]);
      json += ",\"short\":";
      AppendNum(json, c[11]);
      json += ",\"height\":";
      AppendNum(json, c[12]);
      json += ",\"z\":";
      AppendNum(json, c[13]);
      json += '}';
      if (detail)
      {
         // Cytoplasm height mesh: (rings+1) x n vertices x, y, h.
         int32_t dims[2] = { 0, 0 };
         int32_t nv = isc_cell_mesh(w, ccx, ccy, dims, nullptr, 0);
         buf.assign(static_cast<size_t>(std::max(0, nv)) * 3, 0.0);
         if (nv > 0)
            nv = isc_cell_mesh(w, ccx, ccy, dims, buf.data(), nv);
         json += ",\"mesh\":{\"rings\":" + std::to_string(dims[0]) + ",\"n\":" + std::to_string(dims[1]) + ",\"v\":[";
         for (int32_t k = 0; k < nv; ++k)
         {
            toWorld(buf[3 * k], buf[3 * k + 1], wx, wy);
            json += k ? ",[" : "[";
            AppendNum(json, wx);
            json += ',';
            AppendNum(json, wy);
            json += ',';
            AppendNum(json, buf[3 * k + 2]);
            json += ']';
         }
         json += "]}";
         // Microtubule centrelines.
         int32_t totalPts = 0;
         const int32_t nMt = isc_cell_microtubules(w, ccx, ccy, nullptr, 0, nullptr, 0, &totalPts);
         buf.assign(static_cast<size_t>(std::max(0, totalPts)) * 3, 0.0);
         lens.assign(static_cast<size_t>(std::max(0, nMt)), 0);
         if (nMt > 0)
            isc_cell_microtubules(w, ccx, ccy, buf.data(), totalPts, lens.data(), nMt, &totalPts);
         json += ",\"mts\":[";
         size_t p = 0;
         for (int32_t m = 0; m < nMt; ++m)
         {
            json += m ? ",[" : "[";
            for (int32_t k = 0; k < lens[static_cast<size_t>(m)]; ++k, ++p)
            {
               toWorld(buf[3 * p], buf[3 * p + 1], wx, wy);
               json += k ? ",[" : "[";
               AppendNum(json, wx);
               json += ',';
               AppendNum(json, wy);
               json += ',';
               AppendNum(json, buf[3 * p + 2]);
               json += ']';
            }
            json += ']';
         }
         json += ']';
         // Nuclear pores (isc_cell_npcs): centre x, y, z, the outward normal and e1, in world um / unit vectors.
         std::vector<double> pores(static_cast<size_t>(ISC_NPC_STRIDE) * 1024);
         int32_t np = isc_cell_npcs(w, ccx, ccy, pores.data(), 1024);
         if (np > 1024)
         {
            pores.resize(static_cast<size_t>(ISC_NPC_STRIDE) * np);
            np = isc_cell_npcs(w, ccx, ccy, pores.data(), np);
         }
         json += ",\"npcs\":[";
         for (int32_t k = 0; k < np; ++k)
         {
            const double* q = pores.data() + static_cast<size_t>(k) * ISC_NPC_STRIDE;
            double v[ISC_NPC_STRIDE];
            toWorld(q[0], q[1], v[0], v[1]);
            v[2] = q[2];
            for (int a = 3; a < ISC_NPC_STRIDE; a += 3)   // directions: the rotation only
            {
               v[a] = q[a] * cr - q[a + 1] * sr;
               v[a + 1] = q[a] * sr + q[a + 1] * cr;
               v[a + 2] = q[a + 2];
            }
            json += k ? ",[" : "[";
            for (int a = 0; a < ISC_NPC_STRIDE; ++a)
            {
               if (a)
                  json += ',';
               AppendNum(json, v[a]);
            }
            json += ']';
         }
         json += ']';
      }
      json += '}';
   }
   json += ']';
   // The DNA-origami molecules (a nanoruler world; none in a cell field): isc_origami_in_window's row, the bent
   // outline, and with detail every designed strand: k, n, x, y, z (world um), the straight-frame x, y, h and the bent
   // X, Y (nm), fluorescent (0/1 under the label).
   std::vector<double> mols(static_cast<size_t>(ISC_ORIGAMI_STRIDE) * 256);
   int32_t nm = isc_origami_in_window(w, x0, y0, x1, y1, mols.data(), 256);
   if (nm > 256)
   {
      mols.resize(static_cast<size_t>(ISC_ORIGAMI_STRIDE) * nm);
      nm = isc_origami_in_window(w, x0, y0, x1, y1, mols.data(), nm);
   }
   if (nm < 0)
   {
      err = "origami query failed";
      return false;
   }
   json += ",\"origami\":[";
   for (int32_t i = 0; i < nm; ++i)
   {
      const double* m = mols.data() + static_cast<size_t>(i) * ISC_ORIGAMI_STRIDE;
      const int32_t tx = static_cast<int32_t>(m[0]), ty = static_cast<int32_t>(m[1]), mi = static_cast<int32_t>(m[2]);
      static const char* const kKeys[ISC_ORIGAMI_STRIDE] = { "tx", "ty", "i", "design", "x", "y", "yaw", "roll",
                                                              "endAngle", "fold" };
      json += i ? ",{" : "{";
      for (int k = 0; k < ISC_ORIGAMI_STRIDE; ++k)
      {
         json += k ? ",\"" : "\"";
         json += kKeys[k];
         json += "\":";
         AppendNum(json, m[k]);
      }
      constexpr int32_t kPerSide = 48;
      std::vector<double> o(static_cast<size_t>(4 * (kPerSide + kPerSide / 4)));
      const int32_t no = isc_origami_outline(w, tx, ty, mi, kPerSide, o.data(), static_cast<int32_t>(o.size() / 2));
      json += ",\"outline\":[";
      for (int32_t k = 0; k < no; ++k)
      {
         json += k ? ",[" : "[";
         AppendNum(json, o[2 * static_cast<size_t>(k)]);
         json += ',';
         AppendNum(json, o[2 * static_cast<size_t>(k) + 1]);
         json += ']';
      }
      json += ']';
      if (detail)
      {
         const int32_t ns = isc_origami_sites(w, tx, ty, mi, nullptr, 0);
         buf.assign(static_cast<size_t>(std::max(0, ns)) * ISC_ORIGAMI_SITE_STRIDE, 0.0);
         if (ns > 0)
            isc_origami_sites(w, tx, ty, mi, buf.data(), ns);
         json += ",\"sites\":[";
         for (int32_t k = 0; k < ns; ++k)
         {
            json += k ? ",[" : "[";
            for (int f = 0; f < ISC_ORIGAMI_SITE_STRIDE; ++f)
            {
               if (f)
                  json += ',';
               AppendNum(json, buf[static_cast<size_t>(k) * ISC_ORIGAMI_SITE_STRIDE + f]);
            }
            json += ']';
         }
         json += ']';
      }
      json += '}';
   }
   json += "]}";
   return true;
}

} // namespace sim
