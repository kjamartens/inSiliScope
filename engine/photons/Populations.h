// SPDX-License-Identifier: BSD-3-Clause
// A movie's emitters as image formation takes them: a group per emitting (structure, state), a continuous population.
#pragma once

#include "photons/Emission.h"
#include "photons/States.h"
#include "structure/BlinkEvent.h"

#include <cstddef>
#include <vector>

namespace sim {
namespace photons {

// A (structure, state) with its PSF and detected photons per frame.
struct Group
{
   // What it emits (photons/Emission.h): the structure and state, the detected light's PSF wavelength, the detected
   // photons per frame, the state's excitation rate and lifetime, its excitation per laser line.
   photons::EmitterGroup em;
   size_t index = 0;   // its place in the movie's groups: its optics are the imager's, its photon colour the movie's
   // The blink mean-field regime (main groups of a blinking label; photons/States.h).
   photons::BlinkRegime regime;
};

// A continuous population (WideField dyes, a PALM pre state, the dSTORM
// initial ON): mean-field or per dye per frame.
struct Population
{
   int structure = 0, state = 0;
   size_t group = 0;
   long nZ = 0, nSlab = 0;
   bool meanFieldAt0 = false, needWindows = false;
   // A host's map (Survey): the survival at frame 0 averaged over the places the light reaches, and the decay rate
   // averaged with the survival as its weight (the mean-field switch: meanSurvival exp(-surveyRate t)).
   photons::Survival survival;
   // Its kinetics and photons per dye (photons/States.h): the rates, under a map the weight entries and their
   // photons, a blink population's kinetics on its clock, the light its dyes read.
   photons::PopulationKinetics kin;
   std::vector<BlinkEvent> wins;
   size_t index = 0;   // its place in the movie's populations: its images are the imager's (PopulationImages)
   long meanFieldFrames = 0, perDyeFrames = 0;
};

} // namespace photons
} // namespace sim
