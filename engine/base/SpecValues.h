// SPDX-License-Identifier: BSD-3-Clause
// A spec's values: the named options of one microscope, sample and measurement, numbers by name with the text options
// beside them. Only the type: the options, their defaults and readers are the orchestrator's (scope/Spec.h, scope/Light.h).
// (Was in scope/Spec.h; a header of its own since 2026-12-09, so the light's records can hold a kinetic env.)
#pragma once

#include <map>
#include <string>

namespace sim {

// Option values by name; missing ones take their default. Besides the named
// options, "p.<name>" passes a core world parameter through (the prototype's
// names, e.g. p.mtWobbleTurn); unknown p.* names are ignored. "zern.<j>"
// (j = 0..27) sets Zernike coefficient j in waves, replacing the preset's.
// "<prefix>-dye.<field>" (prefix mt) and "dye<N>.<field>" override a field
// of a structure's dye or of slot N (DyeFieldNames()).
// The text options (2026-11-19, ScopeTextOptions: bfp-maps, the BFP light maps' equations) ride beside the numbers in
// `text`: a copy of a spec keeps them; a spec's text is "name=\"...\"" (ParseScopeSpec, ScopeSpecText).
struct ScopeSpec : std::map<std::string, double>
{
   using std::map<std::string, double>::map;
   ScopeSpec() = default;
   std::map<std::string, std::string> text;
};

// The inputs a dye's rates depend on (ScopeKineticEnv): the options of the
// lasers, excitation filter, dichroic, the imager concentrations, and the
// dyes with their modes and overrides. An epoch of the adapter's
// illumination history.
using KineticEnv = ScopeSpec;

} // namespace sim
