# Tests that fail because of known defects in the 2018 code.
#
# They run on every build and are expected to fail. When a fix lands, the
# test starts passing, CTest then reports it as failed (WILL_FAIL), and the
# entry must be removed from this list in the same pull request.
# Each entry names the defect; see docs/known-defects.md.
set(TESTH_KNOWN_FAILURES
  # Paxson does not normalise its output to unit variance.
  gen_Paxson_variance
  # Uncorrected R/S is biased upwards for anti-persistent series
  # (no Anis-Lloyd correction).
  est_RS_H0.3
  # EBP indexes crossings[] out of bounds and uses fixed crossing levels.
  est_EBP_H0.3 est_EBP_H0.5 est_EBP_H0.7 est_EBP_H0.9
)
# DFA reads one element past each window and past the end of the series.
# Only the sanitizer build detects this; without it the estimates happen to
# fall inside the tolerance.
if(TESTH_SANITIZE)
  list(APPEND TESTH_KNOWN_FAILURES
    est_DFA_H0.3 est_DFA_H0.5 est_DFA_H0.7 est_DFA_H0.9)
endif()
set_tests_properties(${TESTH_KNOWN_FAILURES} PROPERTIES WILL_FAIL TRUE)
