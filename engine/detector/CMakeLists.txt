# engine/detector: 6 the detector: the camera noise chain, its per-pixel maps, the camera presets.
isc_engine_library(detector
  SOURCES
    Camera.cpp
    CameraStage.cpp
    NoiseMaps.cpp
  DEPS base catalog imaging
)
# The C ABI (include/insiliscope/detector.h): the shared library insiliscope_detector (a camera frame from photons).
isc_engine_capi(detector
  INCLUDE ${CMAKE_CURRENT_SOURCE_DIR}/include
  SOURCES
    capi.cpp
  LIBS isc_detector
)
