// SPDX-License-Identifier: BSD-3-Clause
// Bleaching weights on a lattice of entries: how a grid cell reads its weight between a host clock map's nodes.

#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace sim {

// Bleaching weights on a lattice of entries (2026-10-15; a host clock map's entries, at its nodes): wb holds count
// entries per band, nx per lattice row. Grid cell c reads them log-bilinearly -- exp of the bilinear mix of the logs of
// the entries corner[c], + 1, + nx, + nx + 1 at (fx[c], fy[c]); a Chebyshev term's rate linearly -- so a cell's weight
// is that of its own place, as a dye's clock is (the clock is bilinear between the map's nodes); or, when its corner is
// kNone or one of them holds no weight (none lit, another bleach group), its tile's entry tile[c]. Equal corners give
// their weight exactly.
struct BleachWeightMap
{
   static constexpr uint32_t kNone = 0xFFFFFFFFu;
   size_t count = 0, nx = 0;
   std::vector<uint32_t> tile, corner;
   std::vector<float> fx, fy;
   bool operator==(const BleachWeightMap& o) const
   {
      return count == o.count && nx == o.nx && tile == o.tile && corner == o.corner && fx == o.fx && fy == o.fy;
   }
};

} // namespace sim
