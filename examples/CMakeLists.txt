# The example programs. Each has a file of expected output; the tests called
# example_* run them and compare.
set(EXAMPLES quickstart generators loglog stream aggregate datafile process)

add_executable(compare_output compare_output.c)
if(NOT MSVC)
  target_link_libraries(compare_output PRIVATE m)
endif()

function(testh_add_example_test name program args)
  if(TESTH_BUILD_TESTS)
    add_test(NAME example_${name} COMMAND ${CMAKE_COMMAND}
      -DPROGRAM=$<TARGET_FILE:${program}> "-DARGS=${args}"
      -DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/${name}.txt
      -DEXPECTED=${CMAKE_CURRENT_SOURCE_DIR}/expected/${name}.txt
      -DCOMPARE=$<TARGET_FILE:compare_output>
      -P ${CMAKE_CURRENT_SOURCE_DIR}/run_example.cmake)
  endif()
endfunction()

foreach(e ${EXAMPLES})
  add_executable(${e} ${e}.c)
  target_link_libraries(${e} PRIVATE testh)
  testh_add_example_test(${e} ${e} "")
endforeach()
target_compile_definitions(datafile PRIVATE
  DATA_FILE="${CMAKE_CURRENT_SOURCE_DIR}/data/traffic.txt")

# The programs of the Monte Carlo studies, on one small case each. The full
# results are in docs/benchmark and docs/aggregation.
if(UNIX)
  testh_add_example_test(benchmark testh_benchmark
    "davies-harte 0.7 512 20 1 rs,dfa,whittle,wavelet,mle --header")
  testh_add_example_test(aggregation testh_aggregation
    "msc 0.7 4096 5 1 1,4,16 whittle,wavelet --header")
endif()
