# engine/imaging: 5 image formation: PSF kernels and their cache, the splat of emitters, a layer's collected light, the slide's and the beads' images, the confocal pinhole, image shifts.
isc_engine_library(imaging
  SOURCES
    BackgroundMap.cpp
    BeadKernel.cpp
    BeadMovie.cpp
    BinnedBlinks.cpp
    CpuImager.cpp
    EmitterSplat.cpp
    ImageShift.cpp
    KernelBoxPart.cpp
    KernelSplat.cpp
    LayerCollection.cpp
    Pinhole.cpp
    PinholeKernel.cpp
    PlaneConvolution.cpp
    PlaneConvolutionFrames.cpp
    PlaneConvolutionSpectra.cpp
    PlaneImages.cpp
    PlanePsf.cpp
    PsfKernelCache.cpp
    SlideImage.cpp
    SplatAvx2.cpp
    SplatSse2.cpp
    TransmittedImage.cpp
    ShotNoise.cpp
    UnitSplat.cpp
    ZernikeModes.cpp
    ZernikePsf.cpp
  DEPS base lightfield structure imaging_jvm photons fieldprop motion sample photophysics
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

# The PSFGenerator models (RichardsWolf, GibsonLanni) through an in-process JVM: a target of its own, the one that
# calls into the GPL-3.0 jar. Windows only (elsewhere the file is empty).
isc_engine_library(imaging_jvm
  SOURCES
    jvm/JvmPsf.cpp
  DEPS base
)
if(WIN32 AND NOT EMSCRIPTEN)
  target_include_directories(isc_imaging_jvm PRIVATE ${PROJECT_SOURCE_DIR}/third_party/jni ${PROJECT_SOURCE_DIR}/third_party/jni/win32)
endif()
# The C ABI (include/insiliscope/imaging.h): the shared library insiliscope_imaging (the PSF kernel stack).
isc_engine_capi(imaging
  INCLUDE ${CMAKE_CURRENT_SOURCE_DIR}/include
  SOURCES
    capi.cpp
  LIBS isc_imaging
)
