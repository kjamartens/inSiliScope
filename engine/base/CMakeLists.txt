# engine/base: threads, timing, memory report, cache folder, FFT, counter RNG, CSV numbers; and the world model's
# base: pcg4d (rng.h), the JS-exact math (jsmath*) and its worker pool (WorldPool).
option(ISC_STD_MATH "Control experiment: platform libm instead of the V8 fdlibm port" OFF)
if(ISC_STD_MATH)
  set(ISC_MATH_SRC jsmath_std.cpp)
else()
  set(ISC_MATH_SRC jsmath_fdlibm.cpp)
endif()
isc_engine_library(base
  SOURCES
    AsyncTrash.cpp
    CsvNumber.cpp
    Fft2d.cpp
  WORLD_SOURCES
    jsmath.cpp
    ${ISC_MATH_SRC}
    WorldPool.cpp
)
if(NOT EMSCRIPTEN)
  # Every library uses this one, so what is PUBLIC here reaches them all. Floating point: no contraction into FMA,
  # no fast-math, so native and WASM evaluate every expression as written, and as the JS the goldens came from did
  # (the Emscripten side: world_abi/CMakeLists.txt and cli/CMakeLists.txt). /fp:precise does not contract unless
  # /fp:contract is given.
  if(MSVC)
    target_compile_options(isc_base PUBLIC /fp:precise /W3)
  else()
    target_compile_options(isc_base PUBLIC -ffp-contract=off -fno-fast-math -Wall)
  endif()
  if(WIN32)
    target_compile_definitions(isc_base PUBLIC NOMINMAX _CRT_SECURE_NO_WARNINGS)
  else()
    find_package(Threads REQUIRED)
    target_link_libraries(isc_base PUBLIC Threads::Threads)
  endif()
endif()
