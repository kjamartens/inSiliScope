# engine/gpu: GPU backends: the fused blink splat + camera noise on Direct3D 11 (the WideField hosts and the WGSL follow in phase 4).
isc_engine_library(gpu
  SOURCES
    SplatD3D11.cpp
  DEPS base imaging detector
)
if(WIN32 AND NOT EMSCRIPTEN)
  target_link_libraries(isc_gpu PUBLIC d3d11 d3dcompiler dxgi)
endif()
