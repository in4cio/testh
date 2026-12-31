# Runs PROGRAM with ARGS (separated by spaces), stores its output in OUTPUT,
# and compares it with EXPECTED using COMPARE.
separate_arguments(ARGS)
execute_process(COMMAND ${PROGRAM} ${ARGS} OUTPUT_FILE ${OUTPUT} RESULT_VARIABLE rc)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "${PROGRAM} failed: ${rc}")
endif()
execute_process(COMMAND ${COMPARE} ${EXPECTED} ${OUTPUT} RESULT_VARIABLE rc)
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "${OUTPUT} differs from ${EXPECTED}")
endif()
