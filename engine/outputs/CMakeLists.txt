# engine/outputs: side outputs: the voxelizer (ground truth and photon arrivals follow).
isc_engine_library(outputs
  SOURCES
    Voxelize.cpp
  DEPS base
)
