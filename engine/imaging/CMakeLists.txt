# engine/imaging: 5 image formation: PSF kernels (Zernike modes, the Gibson-Lanni + Zernike model), the splat kernel, image shifts.
isc_engine_library(imaging
  SOURCES
    ImageShift.cpp
    SplatAvx2.cpp
    SplatSse2.cpp
    ZernikeModes.cpp
    ZernikePsf.cpp
  DEPS base
)
# The splat kernel's AVX2 copy (SplatKernel.h): this one file gets the AVX2 flag on x86-64 and the dispatcher picks it
# at run time; everything else keeps the baseline instruction set. No contraction into FMA (/fp:precise without
# /fp:contract, -ffp-contract=off), so it is bit-exact with the baseline copy (ctest sr_render).
if(NOT EMSCRIPTEN AND CMAKE_SYSTEM_PROCESSOR MATCHES "(x86_64|AMD64|amd64)")
  if(MSVC)
    set_source_files_properties(SplatAvx2.cpp PROPERTIES COMPILE_OPTIONS "/arch:AVX2")
  else()
    set_source_files_properties(SplatAvx2.cpp PROPERTIES COMPILE_OPTIONS "-mavx2")
  endif()
endif()
