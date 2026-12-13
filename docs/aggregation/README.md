# Aggregation-scale study of the generators

`aggregation.csv` is the output of

    tools/run_aggregation.sh build/testh_aggregation > docs/aggregation/aggregation.csv

(Release build, four cores, about 75 minutes). Every generator produced 100
fGn series of length 65,536 for each H on 0.1, ..., 0.9 that it accepts
(fbm-sga needs H >= 0.5, renewal H > 0.5). Each series was aggregated in
non-overlapping blocks of m = 1, 2, 4, ..., 64 and H was estimated on the
aggregated series with whittle, local-whittle and wavelet (Haar). Columns:

    generator,h,n,m,estimator,reps,ok,mean,bias,sd,rmse

For exact fGn the aggregated series is again fGn with the same H, so the
estimates should not depend on m. Davies-Harte is the control.

## Findings

- **davies-harte** (control): whittle and wavelet within 0.005 of H at every
  m; local-whittle within 0.01 except H = 0.1 (down to -0.027, the
  lower-boundary effect of that estimator).
- **paxson**: indistinguishable from exact fGn (whittle and wavelet within
  0.003 at every m and H).
- **arfima** (phi = theta = 0): whittle bias +0.116 at H = 0.1 and -0.068 at
  H = 0.9 for m = 1, shrinking with m (below 0.01 for H >= 0.3 from m = 16);
  local-whittle unbiased at every m. This is the behaviour expected of an
  asymptotically self-similar model.
- **fbm-sga**: whittle reads 0.026 to 0.083 low for H = 0.6 to 0.9, and the
  bias does not shrink with m. The Haar wavelet estimator sees no bias
  (within 0.003 for m <= 16), because the generator imposes the fGn variance
  exactly on aligned dyadic blocks, which is what the Haar estimator measures.
- **3spg**: whittle reads high at both ends of the range (+0.105 at H = 0.1,
  +0.038 at H = 0.9), close to H for 0.5 to 0.7, independent of m; wavelet
  unbiased for m <= 16; local-whittle fluctuates with m (up to +0.068 at
  H = 0.9).
- **renewal** (1000 sources): whittle reads low on the raw series (down to
  -0.13) and every estimator reads high for m >= 2 (up to +0.19), slowly
  decreasing with m.
- **msc** (multiscale conditional, q = 16; same cells, run separately in
  about 9 minutes): whittle within 0.002 for H >= 0.5 at every m; for
  H < 0.5 it reads slightly high at intermediate m (largest +0.017 at
  H = 0.1, m = 16, back to 0.000 at m = 64), the scale of the blocks the
  generator conditions on. Wavelet within 0.021 (largest at H = 0.1, m = 8);
  local-whittle follows the control except at H <= 0.2 (down to -0.050 at
  H = 0.1). Largest whittle bias over all cells: 0.017, against 0.005 for
  the control, 0.083 for fbm-sga and 0.108 for 3spg.
