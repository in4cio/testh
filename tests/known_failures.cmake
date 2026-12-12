# Tests that fail because of known defects in the 2018 code.
#
# They run on every build and are expected to fail. When a fix lands, the
# test starts passing, CTest then reports it as failed (WILL_FAIL), and the
# entry must be removed from this list in the same pull request.
# Each entry names the defect; see docs/known-defects.md.
set(TESTH_KNOWN_FAILURES
  # gen_Gaussian with TestH_fBm calls proc_FractionalBrownianMotion on a
  # process without scales, which rejects it and exits.
  gen_Gaussian_fbm
  # Hosking and 3SPG cumulate the running value in place, so the fBm path
  # feeds fBm values back into the fGn recursion.
  gen_Hosking_fbm
  gen_3SPG_fbm
  # Davies-Harte ignores TestH_fBm, scales the output by 1/N, and builds the
  # complex Gaussian step from two real draws.
  gen_DaviesHarte_fbm
  gen_DaviesHarte_variance
  # Paxson does not normalise its output to unit variance.
  gen_Paxson_variance
  # Uncorrected R/S is biased upwards for anti-persistent series
  # (no Anis-Lloyd correction).
  est_RS_H0.3
  # stat_AbsoluteMomentsTime applies integer abs() to doubles.
  est_VT_H0.3 est_VT_H0.5 est_VT_H0.7 est_VT_H0.9
  est_AMT_H0.3 est_AMT_H0.5 est_AMT_H0.7 est_AMT_H0.9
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
