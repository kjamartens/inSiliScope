# engine/outputs: side outputs: ground truth, photon arrivals, the voxelizer.
isc_engine_library(outputs
  SOURCES
    GroundTruth.cpp
    PhotonArrivals.cpp
    Voxelize.cpp
  DEPS base catalog imaging
)
