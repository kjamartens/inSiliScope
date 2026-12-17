# engine/detector: 6 the detector: the camera noise chain, its per-pixel maps, the camera presets.
isc_engine_library(detector
  SOURCES
    Camera.cpp
    CameraStage.cpp
    NoiseMaps.cpp
  DEPS base catalog imaging
)
