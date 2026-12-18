add_executable(isc_parity parity_main.cpp)
target_link_libraries(isc_parity PRIVATE insiliscope_core)
# White-box test: needs the world model's internal headers (engine/structure, engine/base).
target_include_directories(isc_parity PRIVATE ${PROJECT_SOURCE_DIR}/engine)
if(MSVC)
  target_compile_definitions(isc_parity PRIVATE _CRT_SECURE_NO_WARNINGS)
endif()
if(EMSCRIPTEN)
  target_link_options(isc_parity PRIVATE -O3 -sNODERAWFS=1 -sALLOW_MEMORY_GROWTH=1 -sENVIRONMENT=node)
endif()

# World checks (determinism, tiling, packing off, dye statistics).
add_executable(isc_world_tests world_tests.cpp)
target_link_libraries(isc_world_tests PRIVATE insiliscope_core)
target_include_directories(isc_world_tests PRIVATE ${PROJECT_SOURCE_DIR}/engine)
if(EMSCRIPTEN)
  target_link_options(isc_world_tests PRIVATE -O3 -sALLOW_MEMORY_GROWTH=1 -sENVIRONMENT=node)
endif()

# Per-phase core timing (not a test): isc_core_bench [seed] [windowUm].
add_executable(isc_core_bench core_bench.cpp)
target_link_libraries(isc_core_bench PRIVATE insiliscope_core)
target_include_directories(isc_core_bench PRIVATE ${PROJECT_SOURCE_DIR}/engine)
if(EMSCRIPTEN)
  target_link_options(isc_core_bench PRIVATE -O3 -sALLOW_MEMORY_GROWTH=1 -sENVIRONMENT=node)
endif()

# The clock map's speed check (ABI 14; not a test): isc_map_bench [seed] [--no-regions].
add_executable(isc_map_bench map_bench.cpp)
target_link_libraries(isc_map_bench PRIVATE insiliscope_core)
target_include_directories(isc_map_bench PRIVATE ${PROJECT_SOURCE_DIR}/engine)
if(EMSCRIPTEN)
  target_link_options(isc_map_bench PRIVATE -O3 -sALLOW_MEMORY_GROWTH=1 -sENVIRONMENT=node)
endif()

# Golden vectors (spec/golden): bit-identical to the frozen reference (ref.txt).
find_program(ISC_NODE node NAMES node nodejs)
if(EMSCRIPTEN AND NOT ISC_NODE)
  set(ISC_NODE ${NODE_JS_EXECUTABLE})
endif()
# world_checks: one test per section of world_tests.cpp (its Sections() list), so
# `ctest -j` runs them side by side; isc_world_tests without an argument runs all.
set(ISC_WORLD_SECTIONS basics determinism dye_statistics events caches label_model kinetics_history
  c_api block_injection density3d optical_volume edge_and_height microtubules clock_map origami npcs lamin fiducials)
# (the thread checks compare 8 threads with 1: natively only, WASM has no threads)
if(NOT EMSCRIPTEN)
  list(APPEND ISC_WORLD_SECTIONS threads)
endif()
foreach(sec IN LISTS ISC_WORLD_SECTIONS)
  if(EMSCRIPTEN)
    if(ISC_NODE)
      add_test(NAME world_checks.${sec} COMMAND ${ISC_NODE} $<TARGET_FILE:isc_world_tests> ${sec})
    endif()
  else()
    add_test(NAME world_checks.${sec} COMMAND isc_world_tests ${sec})
  endif()
endforeach()
if(ISC_NODE)
  add_test(NAME golden_vectors
    COMMAND ${ISC_NODE} ${CMAKE_CURRENT_SOURCE_DIR}/golden.mjs $<TARGET_FILE:isc_parity>)
endif()
isc_cap_test_threads()
