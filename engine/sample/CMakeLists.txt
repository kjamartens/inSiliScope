# engine/sample: the mounted sample: the world behind the C ABI as the engine asks it -- structure queries (dyes, beads, densities, the index volume) and photophysics queries (blinks, continuous windows).
isc_engine_library(sample
  SOURCES
    DensityPlanes.cpp
    DyeIndex.cpp
    IndexVolume.cpp
    Sample.cpp
    SampleForms.cpp
    SampleKinetics.cpp
  DEPS base structure world_abi
)
