# Known defects in the 2018 code

These were found in a review in December 2026. Each one is covered by a test
listed in `tests/known_failures.cmake` where a test can show it. Fixing a
defect means removing its entry from that file in the same pull request.

The `legacy-2018` branch holds the code exactly as it was in May 2018.
`tests/baseline/pre-fixes-n4096.csv` records every generator x H x estimator
result at fixed seeds before any fix, for before/after comparisons
(`build/testh_baseline 4096`).

## Generators

| Generator | Defect | Test |
| --- | --- | --- |
| Paxson | method limit, not a bug: the synthesis is periodic, so below about 2^12 points the ACF falls short of fGn (0.24 against 0.27 at lag 1, N = 1024) | none |

## Estimators

| Estimator | Defect | Test |
| --- | --- | --- |
| EBP | method limit: needs long series (N >= 2^16 for H = 0.5; NaN for H = 0.3 at 2^16) | `est_EBP_H0.3` |
| R/S | no Anis-Lloyd correction (method bias for H < 0.5) | `est_RS_H0.3` |
| Wavelet (Abry-Veitch) | with 2-4 vanishing moments, anti-persistent fGn is biased low at the first octaves (H = 0.2, n = 10^4, j1 = 2: mean 0.145 with 2 moments, 0.200 with Haar). The data are used directly as approximation coefficients; a proper MRA initialisation (Veitch, Taqqu and Abry, 2000) would fix this. Default is Haar. The SE ignores within-octave correlation and is low for long series: at n = 32768, by 14% at H = 0.1, 1% at H = 0.5 and 5% at H = 0.8 (`docs/benchmark/estimators.csv`). | none yet |
| Periodogram | fit band hard-coded to the lowest 2% of frequencies; N must be a power of 2; a constant series gives H = 0.5 instead of no estimate | none yet |

## Library-wide

- Leak detection is on for the `api` test, which runs every generator and
  estimator through `testh.h`; the leaks it found in R/S, VT/AMT, Higuchi,
  `reg_CoefficientOfDetermination` and `proc_DeleteProcess` are fixed. The
  other tests still run with leak detection off.
- The process interface ends the program on invalid arguments and on files it
  cannot open (`io_PrintErr`). `testh.h` validates its arguments first and
  always returns a status code. Running out of memory never ends the program:
  `testh.h` returns `TH_ENOMEM`, and the process interface returns NULL or NAN
  (`util_MemHasFailed`). The `out_of_memory` test makes every allocation fail
  in turn.
- Verbosity and output flags are global variables. `testh.h` sets them to
  silent for the duration of each call, so it is not thread-safe yet.
- Regression helpers swap slope and intercept between
  `reg_LeastSquareMeans` and `reg_LeastSquareMeansLimited`.
