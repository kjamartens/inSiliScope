// SPDX-License-Identifier: BSD-3-Clause
// The fluorescent slide's dye choices (Mix, then the library's dyes) and the light preset a choice takes.
// (Was in Slide.h; a header of its own since 2026-12-09.)
#pragma once

#include <string>
#include <vector>

namespace sim {

// The slide's dyes: Mix, then the library's (DyeIds()).
const std::vector<std::string>& SlideDyeNames();
// The slide's light preset (data/dyes/light_path.json Slide-*): Mix: Slide-561; a library dye: the Slide preset with the
// filters of the dye's WideField preset (its default mode's when it has none), else Slide-561.
std::string SlideLightPresetId(int dye);

} // namespace sim
