foreach(t rng special generator estimator api gauss spectral wavelet msc stream)
  add_executable(test_${t} test_${t}.c)
  target_link_libraries(test_${t} PRIVATE testh)
endforeach()

# The library again, with its allocations sent to test_nomem.c, which makes
# them fail one at a time. The forced include comes before the sources can ask
# for POSIX, hence the definition.
if(NOT MSVC)
  list(TRANSFORM TESTH_SOURCES PREPEND "${PROJECT_SOURCE_DIR}/" OUTPUT_VARIABLE nomem_sources)
  add_executable(test_nomem test_nomem.c ${nomem_sources})
  target_include_directories(test_nomem PRIVATE ${PROJECT_SOURCE_DIR}/include ${PROJECT_SOURCE_DIR}/src)
  target_compile_definitions(test_nomem PRIVATE _POSIX_C_SOURCE=200809L)
  target_compile_options(test_nomem PRIVATE
    -include ${CMAKE_CURRENT_SOURCE_DIR}/failing_malloc.h)
  target_link_libraries(test_nomem PRIVATE m)
  add_test(NAME out_of_memory COMMAND test_nomem)
endif()

add_test(NAME rng COMMAND test_rng)
add_test(NAME special_functions COMMAND test_special)
add_test(NAME api COMMAND test_api)
add_test(NAME gauss_samplers COMMAND test_gauss)
add_test(NAME spectral COMMAND test_spectral)
add_test(NAME wavelet COMMAND test_wavelet)
add_test(NAME msc COMMAND test_msc)
add_test(NAME stream COMMAND test_stream)

# Generator ids (include/gen.h): 0 Gaussian, 1 AggRenewal, 2 fBm-SGA,
# 3 3SPG, 4 Hosking, 5 Paxson, 6 Davies-Harte
set(GEN_NAMES Gaussian AggRenewal fBmSGA 3SPG Hosking Paxson DaviesHarte)
foreach(id RANGE 0 6)
  list(GET GEN_NAMES ${id} name)
  foreach(check reproducible fbm)
    add_test(NAME gen_${name}_${check} COMMAND test_generator ${id} ${check})
  endforeach()
endforeach()
# Theory checks apply to the exact or near-exact fGn generators
foreach(id 0 4 5 6)
  list(GET GEN_NAMES ${id} name)
  foreach(check variance acf)
    add_test(NAME gen_${name}_${check} COMMAND test_generator ${id} ${check})
  endforeach()
endforeach()

# Aggregated renewals and fBm-SGA only cover 0.5 <= H < 1 and must refuse
# H = 0.3 (exit with an error) rather than return NaN
foreach(id 1 2)
  list(GET GEN_NAMES ${id} name)
  add_test(NAME gen_${name}_rejects_low_H COMMAND test_generator ${id} lowh)
  set_tests_properties(gen_${name}_rejects_low_H PROPERTIES WILL_FAIL TRUE)
endforeach()
add_test(NAME gen_AggRenewal_variance COMMAND test_generator 1 variance)

# The hierarchical generators also produce unit-variance noise
foreach(id 2 3)
  list(GET GEN_NAMES ${id} name)
  add_test(NAME gen_${name}_variance COMMAND test_generator ${id} variance)
endforeach()

# Lengths that are not powers of two (both FFT generators work on a larger
# power-of-two length and return the first N values)
foreach(n 1000 3001)
  foreach(check variance acf fbm)
    add_test(NAME gen_DaviesHarte_${check}_N${n} COMMAND test_generator 6 ${check} ${n})
  endforeach()
endforeach()
# Paxson is approximate and periodic: below about 2^12 points its ACF falls
# short of fGn (0.24 against 0.27 at lag 1, N = 1024), so the ACF check runs
# only at 3001 (embedded in 4096).
foreach(check variance fbm)
  add_test(NAME gen_Paxson_${check}_N1000 COMMAND test_generator 5 ${check} 1000)
endforeach()
foreach(check variance acf fbm)
  add_test(NAME gen_Paxson_${check}_N3001 COMMAND test_generator 5 ${check} 3001)
endforeach()

# Estimator ids (include/est.h): 1 R/S, 2 VT, 3 AMT, 4 EBP, 5 HEAF,
# 6 Higuchi, 7 DFA, 8 Periodogram
set(EST_NAMES _ RS VT AMT EBP HEAF Higuchi DFA Periodogram)
foreach(id RANGE 1 8)
  list(GET EST_NAMES ${id} name)
  foreach(h 0.3 0.5 0.7 0.9)
    add_test(NAME est_${name}_H${h} COMMAND test_estimator ${id} ${h})
  endforeach()
endforeach()

include(known_failures.cmake)

# Leak checking is off until the generators stop leaking (see
# docs/known-defects.md); memory errors are still fatal.
get_property(_all_tests DIRECTORY PROPERTY TESTS)
set_tests_properties(${_all_tests} PROPERTIES
  ENVIRONMENT "ASAN_OPTIONS=detect_leaks=0;UBSAN_OPTIONS=print_stacktrace=1")
# The array interface must not leak, so its tests run with leak checking on
set_tests_properties(api stream out_of_memory PROPERTIES
  ENVIRONMENT "ASAN_OPTIONS=detect_leaks=1;UBSAN_OPTIONS=print_stacktrace=1")
