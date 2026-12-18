# The engine: one library per folder (docs/dev/ENGINE_LIBRARIES.md; the map: engine/README.md). Includes are written
# from this folder ("base/Parallel.h"), so an include line shows which library it reaches into.
#
# isc_engine_library(<name> SOURCES <files> WORLD_SOURCES <files> DEPS <libraries it uses>):
#   native      a static library isc_<name> that builds alone, with the libraries it uses linked PUBLIC;
#   Emscripten  no library: the modules (cli/CMakeLists.txt) compile the SOURCES themselves, once without and once
#               with pthreads. The WORLD_SOURCES (the world model behind the C ABI: what was core/) are compiled once
#               into insiliscope_core and insiliscope_core_mt (world_abi/CMakeLists.txt), which every module links.
# The SOURCES are collected in the global property ISC_ENGINE_SRC, the WORLD_SOURCES in ISC_WORLD_SRC and the library
# names in ISC_ENGINE_LIBS (cli/CMakeLists.txt: the umbrella insiliscope_sim links them all).
function(isc_engine_library name)
  cmake_parse_arguments(L "" "" "SOURCES;WORLD_SOURCES;DEPS" ${ARGN})
  set(abs "")
  foreach(s ${L_SOURCES})
    list(APPEND abs ${CMAKE_CURRENT_SOURCE_DIR}/${s})
  endforeach()
  set(world "")
  foreach(s ${L_WORLD_SOURCES})
    list(APPEND world ${CMAKE_CURRENT_SOURCE_DIR}/${s})
  endforeach()
  set_property(GLOBAL APPEND PROPERTY ISC_ENGINE_SRC ${abs})
  set_property(GLOBAL APPEND PROPERTY ISC_WORLD_SRC ${world})
  if(EMSCRIPTEN)
    return()
  endif()
  list(APPEND abs ${world})
  set(deps "")
  foreach(d ${L_DEPS})
    list(APPEND deps isc_${d})
  endforeach()
  if(abs)
    add_library(isc_${name} STATIC ${abs})
    set(scope PUBLIC)
  else()
    add_library(isc_${name} INTERFACE)
    set(scope INTERFACE)
  endif()
  target_include_directories(isc_${name} ${scope} ${PROJECT_SOURCE_DIR}/engine)
  target_link_libraries(isc_${name} ${scope} ${deps})
  set_property(GLOBAL APPEND PROPERTY ISC_ENGINE_LIBS isc_${name})
endfunction()

# isc_engine_capi(<name> INCLUDE <dir> SOURCES <files> LIBS <libraries>): a library's C ABI as a shared library
# insiliscope_<name> (phase 8: use from Python / MATLAB / C without the rest of the engine). The header's ISC_API
# exports its functions (ISC_SHARED_BUILD); the engine libraries it uses are linked in, so the file stands alone.
# Not under Emscripten (the modules have their own export lists). The names are collected in ISC_CAPI_LIBS
# (examples/python/CMakeLists.txt runs an example against each).
function(isc_engine_capi name)
  cmake_parse_arguments(C "" "INCLUDE" "SOURCES;LIBS" ${ARGN})
  if(EMSCRIPTEN)
    return()
  endif()
  set(abs "")
  foreach(s ${C_SOURCES})
    list(APPEND abs ${CMAKE_CURRENT_SOURCE_DIR}/${s})
  endforeach()
  add_library(insiliscope_${name} SHARED ${abs})
  target_compile_definitions(insiliscope_${name} PRIVATE ISC_SHARED_BUILD)
  target_include_directories(insiliscope_${name} PUBLIC ${C_INCLUDE})
  target_link_libraries(insiliscope_${name} PRIVATE ${C_LIBS})
  # Only the C functions leave the library (GCC / Clang: the engine's own symbols stay inside).
  set_target_properties(insiliscope_${name} PROPERTIES CXX_VISIBILITY_PRESET hidden VISIBILITY_INLINES_HIDDEN ON)
  if(UNIX AND NOT APPLE)
    target_link_options(insiliscope_${name} PRIVATE -Wl,--exclude-libs,ALL)
  endif()
  set_property(GLOBAL APPEND PROPERTY ISC_CAPI_LIBS insiliscope_${name})
endfunction()
# The static libraries go into those shared ones: position-independent code (GCC / Clang; no effect with MSVC).
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# In dependency order (tools/gen_engine_map.mjs checks the includes against it).
foreach(lib base catalog motion lightfield structure photophysics world_abi sample photons fieldprop imaging detector gpu outputs scope)
  if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/${lib}/CMakeLists.txt)
    add_subdirectory(${lib})
  endif()
endforeach()
