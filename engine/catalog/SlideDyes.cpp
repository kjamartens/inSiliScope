// SPDX-License-Identifier: BSD-3-Clause
// The fluorescent slide's dye names and light preset (SlideDyes.h). (Was in Slide.cpp until 2026-12-09.)
#include "catalog/SlideDyes.h"

#include "catalog/Catalog.h"

#include <cstring>

namespace sim {

const std::vector<std::string>& SlideDyeNames()
{
   static const std::vector<std::string> v = [] {
      std::vector<std::string> n = { "Mix" };
      for (const std::string& id : DyeIds())
         n.push_back(id);
      return n;
   }();
   return v;
}

std::string SlideLightPresetId(int dye)
{
   const std::string fallback = "Slide-561";
   if (dye <= 0 || dye >= static_cast<int>(SlideDyeNames().size()))
      return fallback;
   const DyeData& d = DyeAt(dye - 1);
   int mode = MODE_WIDEFIELD;
   if (!d.modes[mode].present)
      mode = IndexOf(DyeModeNames(), d.defaultMode ? d.defaultMode : "");
   const LightPresetData* q = mode >= 0 && d.modes[mode].lightPreset ? FindLightPreset(d.modes[mode].lightPreset) : nullptr;
   if (!q)
      return fallback;
   for (const std::string& id : LightPresetIds())
   {
      const LightPresetData* s = id.compare(0, 6, "Slide-") ? nullptr : FindLightPreset(id);
      if (s && !std::strcmp(s->dichroic, q->dichroic) && !std::strcmp(s->emissionFilter, q->emissionFilter))
         return id;
   }
   return fallback;
}

} // namespace sim
