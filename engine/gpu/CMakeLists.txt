# engine/gpu: GPU backends: the plane convolution and the blink splat + camera noise over a GpuBackend (WGSL: WebGPU in the viewer, HLSL on Direct3D 11), and the adapter's D3D11 splat.
isc_engine_library(gpu
  SOURCES
    PlaneGpuD3D11.cpp
    PlaneGpuHost.cpp
    SplatD3D11.cpp
    SplatGpu.cpp
    SplatStages.cpp
  DEPS base imaging detector lightfield
)
if(WIN32 AND NOT EMSCRIPTEN)
  target_link_libraries(isc_gpu PUBLIC d3d11 d3dcompiler dxgi)
endif()
