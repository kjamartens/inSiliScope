# engine/base: threads, timing, memory report, cache folder, FFT, counter RNG, CSV numbers.
isc_engine_library(base
  SOURCES
    CsvNumber.cpp
    Fft2d.cpp
)
if(NOT EMSCRIPTEN)
  # Every library uses this one, so what is PUBLIC here reaches them all. Floating point: no contraction into FMA,
  # no fast-math, so native and WASM evaluate every expression as written (the same flags as core/CMakeLists.txt).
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
