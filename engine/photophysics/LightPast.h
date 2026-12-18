// SPDX-License-Identifier: BSD-3-Clause
// A place's past light as a column of dye sees it (the slide, the fiducial beads): the light history's doses there
// as seconds of the light now plus seconds at excitation 1. (Was in Slide.h; a header of its own since 2026-12-09.)
#pragma once

namespace sim {

// A place's past light under a host's light history (LightHistory::DosesAt: its dose there from the light now's
// chapter and from the others, the dose rate the light now gives there and at its beam's peak; the light now's F), as
// seconds of the light now (sec: x the excitation at any height) plus seconds at excitation 1 (exc: every height
// alike). The light now's chapter (its geometry: its heights scale as the light now's) as seconds of the light now
// where it reaches the place (rate >= 1 % of the peak's: exact under an unchanged light, the history lattice's
// interpolation cancels), as excitation where it does not (< 0.1 %: dose / the peak's rate x F), a smooth blend
// between (they differ by the lattice's ~0.2 %); the other chapters as excitation (their heights unknown here: the
// column alike, the per-column model). Seconds of the light now alone (dose / rate) jumped from huge to 0 at the
// footprint's 1e-4 cut where the light now barely reaches (HILO focused high: its sheet meets the coverslip tens of um
// aside; a step across the image, the user's report, 2026-10-30), and gave an earlier light of another geometry the
// light now's heights (epi's past under HILO: over-bleached where the sheet is bright).
struct LightPast { double sec = 0, exc = 0; };
LightPast LightPastAt(double doseNow, double doseOther, double rate, double peakRate, double F);

} // namespace sim
