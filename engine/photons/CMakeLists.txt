# engine/photons: 4a photon generation: a dye state's rates under the light path, a label's physics, the clock map, the slide's and the beads' emission.
isc_engine_library(photons
  SOURCES
    BeadEmission.cpp
    ClockMapView.cpp
    Emission.cpp
    LabelPhysics.cpp
    States.cpp
    PopulationClock.cpp
    SlideEmission.cpp
    StatePhysics.cpp
    WeightEntries.cpp
  DEPS base catalog lightfield world_abi photophysics sample
)
