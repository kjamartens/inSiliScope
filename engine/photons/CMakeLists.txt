# engine/photons: 4a photon generation: a dye state's rates under the light path, a label's physics.
isc_engine_library(photons
  SOURCES
    LabelPhysics.cpp
    StatePhysics.cpp
  DEPS base catalog lightfield world_abi
)
