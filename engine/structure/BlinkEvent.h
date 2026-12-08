// SPDX-License-Identifier: BSD-3-Clause
// One blink or continuous window of one dye in a field of view's frame: what the sample hands the renderers.
// (Was in SMLMSimulation.h; a header of its own since 2026-12-08, so the sample queries need no render code.)
#pragma once

#include <cstdint>

namespace sim {

// A single blinking event: one emitter turning on at tStart (in frame units)
// and off at tEnd (the cell field's blink schedule, SampleSource).
struct BlinkEvent
{
   double xUm = 0.0;
   double yUm = 0.0;
   double zNm = 0.0; // the dye's height relative to the focus reference
   double tStart = 0.0;
   double tEnd = 0.0;
   // Per-blink photon-rate factor (log-normal, mean 1, CV: the dye's photon-cv).
   // Multiplies photonsPerBlink at render time.
   double brightness = 1.0;
   // The cell field's structure (ISC_STRUCT_*), state (ISC_STATE_*: a blink,
   // or a continuous window) and aux draw (issue 16, SampleSource).
   int structure = 0;
   int state = 0;
   double aux = 0.0;
   // The dye's id (the core's per-dye hash; the ground truth's).
   uint32_t id = 0;
   // The excitation factor at the dye's (undrifted) site (Excitation.h; 1 = uniform): multiplies its photons after
   // the brightness (CollectFrameEmitters; JS frameEmitters' o.excite).
   double excite = 1.0;
};

} // namespace sim
