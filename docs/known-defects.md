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
| Gaussian | `TestH_fBm` output exits with "invalid proc_Process structure" | `gen_Gaussian_fbm` |
| Hosking | fBm path feeds cumulated values back into the fGn recursion; first sample fixed at 0 | `gen_Hosking_fbm` |
| 3SPG | fBm path cumulates the running state in place; variance written two different ways (`sqrt(2p(1-p))` vs `sqrt(2p(2-2p))`) | `gen_3SPG_fbm` |
| Davies-Harte | complex Gaussian step built from two real draws; lag N covariance set to 0; output scaled by 1/N; `TestH_fBm` ignored; negative eigenvalues clamped silently; buffers leaked | `gen_DaviesHarte_fbm`, `gen_DaviesHarte_variance` |
| Paxson | output not normalised; correct only for N a power of 2; Nyquist bin not real; buffers leaked | `gen_Paxson_variance` |
| Aggregated renewals | first draw uses Pareto shape H, later draws 3 - 2H; durations truncated to int | none yet |

## Estimators

| Estimator | Defect | Test |
| --- | --- | --- |
| R/S | no Anis-Lloyd correction (method bias for H < 0.5) | `est_RS_H0.3` |
| VT, AMT | `stat_AbsoluteMomentsTime` applies integer `abs()` to doubles | `est_VT_*`, `est_AMT_*` |
| EBP | out-of-bounds `crossings[]`, fixed crossing levels, integer division | `est_EBP_*` |
| Higuchi | integer `abs()` on doubles (NaN on small-amplitude input); O(N^2) prefix sums; leaks | none at unit scale yet |
| DFA | reads past each window and past the series end | `est_DFA_*` (sanitizer builds) |
| Periodogram | fit band hard-coded to the lowest 2% of frequencies; N must be a power of 2 | none yet |

## Library-wide

- Memory leaks in several generators and estimators. Leak detection is off in
  the test suite until they are fixed.
- Errors exit the process (`io_PrintErr`) instead of returning a code.
- Verbosity and output flags are global variables; estimators print to stdout.
- Regression helpers swap slope and intercept between
  `reg_LeastSquareMeans` and `reg_LeastSquareMeansLimited`.
