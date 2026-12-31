cmake_minimum_required(VERSION 3.16)
project(TestH VERSION 0.9.0 LANGUAGES C)

# Python wheels (scikit-build-core) build only the library and the module
if(SKBUILD)
  set(TESTH_BUILD_TESTS OFF CACHE BOOL "" FORCE)
  set(TESTH_BUILD_DEMO OFF CACHE BOOL "" FORCE)
  set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)
  set(TESTH_PYTHON ON CACHE BOOL "" FORCE)
endif()

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

option(TESTH_BUILD_TESTS "Build the TestH test suite" ON)
option(TESTH_BUILD_DEMO "Build the legacy demo program (src/test.c)" ON)
option(TESTH_STRICT "Reject anything that is not standard C11, and warnings" OFF)
option(TESTH_SANITIZE "Build with AddressSanitizer and UBSan" OFF)
option(BUILD_SHARED_LIBS "Build TestH as a shared library" OFF)
option(TESTH_PYTHON "Build the Python extension module" OFF)

set(TESTH_SOURCES
  src/batt.c src/dist.c src/est.c src/func.c src/gen.c src/io.c
  src/proc.c src/reg.c src/rng.c src/sim.c src/stat.c src/util.c
  src/api.c src/gauss.c src/loglog.c src/msc.c src/seq.c src/spectral.c src/stream.c src/wavelet.c)

add_library(testh ${TESTH_SOURCES})
add_library(TestH::testh ALIAS testh)
target_include_directories(testh PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include/testh>)
if(NOT MSVC)
  target_link_libraries(testh PUBLIC m)
  target_compile_options(testh PRIVATE -Wall -Wextra)
endif()
set_target_properties(testh PROPERTIES VERSION ${PROJECT_VERSION} SOVERSION 0
  POSITION_INDEPENDENT_CODE ON)

if(TESTH_SANITIZE AND NOT MSVC)
  add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer)
  add_link_options(-fsanitize=address,undefined)
  target_compile_options(testh PRIVATE -fsanitize=address,undefined -fno-omit-frame-pointer)
  target_link_options(testh PUBLIC -fsanitize=address,undefined)
endif()

# CMAKE_C_EXTENSIONS is off, so this is -std=c11 -pedantic-errors
if(TESTH_STRICT AND NOT MSVC)
  add_compile_options(-pedantic-errors -Werror)
  target_compile_options(testh PRIVATE -pedantic-errors -Werror)
endif()

if(TESTH_BUILD_DEMO)
  add_executable(testh_demo src/test.c)
  target_link_libraries(testh_demo PRIVATE testh)
endif()

if(TESTH_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()

if(NOT SKBUILD)
  include(GNUInstallDirs)
  install(TARGETS testh EXPORT TestHTargets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR})
  install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/testh)
  install(EXPORT TestHTargets NAMESPACE TestH:: DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/TestH)
endif()

if(TESTH_PYTHON)
  add_subdirectory(python)
endif()

if(TESTH_BUILD_DEMO AND UNIX)
  add_executable(testh_baseline tools/baseline.c)
  target_link_libraries(testh_baseline PRIVATE testh)
  add_executable(testh_benchmark tools/benchmark.c)
  target_link_libraries(testh_benchmark PRIVATE testh)
  add_executable(testh_aggregation tools/aggregation.c)
  target_link_libraries(testh_aggregation PRIVATE testh)
endif()
