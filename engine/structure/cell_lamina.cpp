// The nuclear lamina: see cell_lamina.h. (Was in npcs.cpp; a file of its own since 2026-12-08, the function unchanged.)
#include "structure/cell_lamina.h"

#include "base/rng.h"

#include <algorithm>
#include <cmath>
#include <unordered_map>

namespace isc::structure {

std::vector<LaminPoint> BuildLaminForCell(uint32_t seed, int32_t cx, int32_t cy, const Cell& c, const Params& p,
                                          const std::vector<Npc>& pores)
{
   std::vector<LaminPoint> out;
   const double density = p.laminDensity;
   if (!(density > 0)) return out;
   const NucSurfaceMesh M = BuildNucSurfaceMesh(c);
   const double wantD = std::floor(density * M.area + 0.5);
   if (!(wantD > 0)) return out;
   const long want = (long)wantD;
   const long tries = want * NPC_TRIES_PER_PORE;
   const double rEx = std::max(0.0, p.laminNpcExclNm) / 2 * 1e-3, r2 = rEx * rEx;
   // The pore centres on a grid of cells >= rEx (speed only: the answer of testing every pore).
   const double G = rEx > 0 ? rEx : 1;
   std::unordered_map<GridKey, std::vector<size_t>, GridKeyHash> grid;
   auto key = [&](double x, double y, double z) {
      return GridKey{ (int64_t)std::floor(x / G), (int64_t)std::floor(y / G), (int64_t)std::floor(z / G) };
   };
   if (rEx > 0)
      for (size_t o = 0; o < pores.size(); o++) grid[key(pores[o].c.x, pores[o].c.y, pores[o].c.z)].push_back(o);
   const uint32_t salt = seed ^ LAMIN_POS_SALT;
   for (long i = 0; i < tries && (long)out.size() < want; i++) {
      const Pcg4dOut q = Pcg4d(salt, (uint32_t)cx, (uint32_t)cy, (uint32_t)i);
      const SurfaceSample s = NucSamplePoint(c, M, NpcUnit(q.a), NpcUnit(q.b), NpcUnit(q.c));
      const double x = s.pt.x, y = s.pt.y, z = s.pt.z;
      if (!grid.empty()) {
         const GridKey k0 = key(x, y, z);
         bool inPore = false;
         for (int dx = -1; dx <= 1 && !inPore; dx++)
            for (int dy = -1; dy <= 1 && !inPore; dy++)
               for (int dz = -1; dz <= 1 && !inPore; dz++) {
                  auto it = grid.find(GridKey{ k0.x + dx, k0.y + dy, k0.z + dz });
                  if (it == grid.end()) continue;
                  for (size_t o : it->second) {
                     const double ex = x - pores[o].c.x, ey = y - pores[o].c.y, ez = z - pores[o].c.z;
                     if (ex * ex + ey * ey + ez * ez < r2) { inPore = true; break; }
                  }
               }
         if (inPore) continue;
      }
      Pt3 n;
      if (!NucPointNormal(c, M, s, n)) continue;
      out.push_back(LaminPoint{ { x, y, z }, n, (int32_t)i, s.piece });
   }
   return out;
}

} // namespace isc::structure
