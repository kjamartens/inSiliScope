# engine/world_abi: the world model's C ABI (include/insiliscope/insiliscope.h, capi.cpp) over structure and
# photophysics. Consumers link the target insiliscope_core and include "insiliscope/insiliscope.h".
isc_engine_library(world_abi
  WORLD_SOURCES
    capi.cpp
  DEPS base structure photophysics
)
get_property(ISC_WORLD_SRC GLOBAL PROPERTY ISC_WORLD_SRC)
if(NOT EMSCRIPTEN)
  target_include_directories(isc_world_abi PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
  add_library(insiliscope_core INTERFACE)
  target_link_libraries(insiliscope_core INTERFACE isc_world_abi)
  # The same C ABI as a shared library (phase 8: the world model from Python / MATLAB / C): insiliscope_world.
  isc_engine_capi(world
    INCLUDE ${CMAKE_CURRENT_SOURCE_DIR}/include
    SOURCES
      capi.cpp
    LIBS isc_base isc_structure isc_photophysics
  )
else()
  # Under Emscripten the world model is one library of every library's WORLD_SOURCES. Floating point: no contraction
  # into FMA, no fast-math, so native and WASM evaluate every expression exactly as written (and as JS did).
  add_library(insiliscope_core STATIC ${ISC_WORLD_SRC})
  target_include_directories(insiliscope_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include PRIVATE ${PROJECT_SOURCE_DIR}/engine)
  target_compile_options(insiliscope_core PUBLIC -ffp-contract=off -fno-fast-math -Wall)
  # WASM SIMD for the core too (the render code had it): f64x2 lanes are
  # IEEE-exact and nothing reassociates without fast-math, so the same bits
  # (ctest golden_vectors under Node). Needs a SIMD-capable browser (every
  # current one; Safari since 16.4), as the viewer module already did.
  target_compile_options(insiliscope_core PRIVATE -msimd128)
  # The threaded viewer module's core (2026-11-11, cli/CMakeLists.txt insiliscope_scope_mt): the same code with
  # pthreads (base/WorldPool.cpp's workers; the results do not depend on the thread count, world_checks Threads).
  add_library(insiliscope_core_mt STATIC ${ISC_WORLD_SRC})
  target_include_directories(insiliscope_core_mt PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include PRIVATE ${PROJECT_SOURCE_DIR}/engine)
  target_compile_options(insiliscope_core_mt PUBLIC -ffp-contract=off -fno-fast-math -Wall -pthread)
  target_compile_options(insiliscope_core_mt PRIVATE -msimd128)
  target_compile_definitions(insiliscope_core_mt PRIVATE $<TARGET_PROPERTY:insiliscope_core,COMPILE_DEFINITIONS>)

  # WASM module: only the C ABI, for the viewer / webSMLM (and M0 size numbers).
  add_executable(insiliscope_wasm wasm_entry.cpp)
  target_link_libraries(insiliscope_wasm PRIVATE insiliscope_core)
  set(ISC_EXPORTS "_isc_abi_version,_isc_pcg4d,_isc_hash_unit,_isc_params_new,_isc_params_free,_isc_params_set,_isc_pack_window,_isc_world_new,_isc_world_free,_isc_cells_in_window,_isc_sites_in_window,_isc_density_in_window,_isc_density3d_in_window,_isc_optical_volume_in_window,_isc_world_set_dye_cache,_isc_world_set_dye_cache_hard,_isc_world_prefetch,_isc_world_set_label,_isc_world_set_kinetics_history,_isc_events_in_window,_isc_continuous_in_window,_isc_world_set_clock_map,_isc_events_in_map,_isc_continuous_in_map,_isc_continuous_in_map_masked,_isc_dye_details_in_window,_isc_world_prefetch_map,_isc_world_pack_block,_isc_world_set_block,_isc_world_set_cache_dir,_isc_world_flush_cache,_isc_world_version,_isc_cell_outline,_isc_cell_mesh,_isc_cell_microtubules,_isc_cell_nucleus_rings,_isc_cell_npcs,_isc_cell_lamin,_isc_origami_in_window,_isc_origami_outline,_isc_origami_sites,_isc_origami_design_count,_isc_origami_design_id,_isc_origami_heights,_isc_fiducials_in_window,_isc_testtarget_coverage,_isc_testtarget_place,_malloc,_free")
  set_property(GLOBAL PROPERTY ISC_EXPORTS "${ISC_EXPORTS}")   # cli/ links the viewer module with the same list
  target_link_options(insiliscope_wasm PRIVATE
    -O3
    -sMODULARIZE=1 -sEXPORT_NAME=createInsiliscope
    -sENVIRONMENT=web,worker,node
    -sALLOW_MEMORY_GROWTH=1
    -sFILESYSTEM=0
    "-sEXPORTED_FUNCTIONS=[${ISC_EXPORTS}]"
    "-sEXPORTED_RUNTIME_METHODS=[HEAPF64,HEAPF32,HEAP32,HEAPU32,stringToUTF8,lengthBytesUTF8]"
  )
  set_target_properties(insiliscope_wasm PROPERTIES OUTPUT_NAME insiliscope SUFFIX ".js")

  # The same module as one self-contained JS file (WASM inlined as base64),
  # for the viewer (web/, opened from file://, workers built from its source
  # text) and later the webSMLM block. tools/embed_web_module.mjs wraps it
  # into web/insiliscope_module.js.
  add_executable(insiliscope_web wasm_entry.cpp)
  target_link_libraries(insiliscope_web PRIVATE insiliscope_core)
  target_link_options(insiliscope_web PRIVATE
    -O3
    -sMODULARIZE=1 -sEXPORT_NAME=createInsiliscope
    -sENVIRONMENT=web,worker
    -sSINGLE_FILE=1 -sSINGLE_FILE_BINARY_ENCODE=0
    -sALLOW_MEMORY_GROWTH=1
    -sFILESYSTEM=0
    "-sEXPORTED_FUNCTIONS=[${ISC_EXPORTS}]"
    "-sEXPORTED_RUNTIME_METHODS=[HEAPF64,HEAPF32,HEAP32,HEAPU32,stringToUTF8,lengthBytesUTF8]"
  )
  set_target_properties(insiliscope_web PROPERTIES OUTPUT_NAME insiliscope_single SUFFIX ".js")

  # (the webSMLM block's module, insiliscope_block, is in cli/CMakeLists.txt: it links the engine's drift)
endif()
