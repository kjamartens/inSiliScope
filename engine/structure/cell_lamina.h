// The nuclear lamina (2026-10-27; spec/ALGORITHM.md "Nuclear lamina"): points on the nuclear envelope at laminDensity per
// um^2, sampled on the pores' mesh (cell_pores.h) (LAMIN_POS_SALT), none within laminNpcExclNm / 2 of a pore centre. Port of the
// prototype's buildLaminForCell.
// (Was in npcs.h; a file of its own since 2026-12-08.)
#pragma once

#include "structure/cell_outline.h"
#include "structure/cell_pores.h"
#include "structure/params.h"

#include <cstdint>
#include <vector>

namespace isc::structure {

constexpr uint32_t LAMIN_POS_SALT = 0x4C414D31u; // "LAM1"

// One point of the nuclear lamina, cell-local um: on the membrane, the outward unit normal n, its candidate index and
// surface piece.
struct LaminPoint {
   Pt3 c, n;
   int32_t cand;
   int piece;
};

// The lamina points of a cell, in candidate order (= acceptance order): uniform by area at laminDensity per um^2, none
// within laminNpcExclNm / 2 of a centre of `pores` (BuildNpcsForCell of the same cell; 3D), no spacing between points
// (random; a patterned network replaces this function). Candidate i is Pcg4d(seed ^ LAMIN_POS_SALT, cx, cy, i) (its
// fourth word unused); round(density x area) points or NPC_TRIES_PER_PORE x that many candidates. A pure function of
// (seed, cell address, params).
std::vector<LaminPoint> BuildLaminForCell(uint32_t seed, int32_t cx, int32_t cy, const Cell& c, const Params& p,
                                          const std::vector<Npc>& pores);

} // namespace isc::structure
