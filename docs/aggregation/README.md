# Aggregation-scale study of the generators

`aggregation.csv` is the output of

    tools/run_aggregation.sh build/testh_aggregation > docs/aggregation/aggregation.csv

(Release build, four cores, about 2.5 hours). Every generator produced fGn
series of 2^20 = 1,048,576 values for each H on 0.1, ..., 0.9 that it accepts
(fbm-sga needs H >= 0.5, renewal H > 0.5). Each series was aggregated in
non-overlapping blocks of m = 1, 2, 4, ..., 1024, which leave at least 1024
values, and H was estimated on the aggregated series with whittle,
local-whittle and wavelet (Haar). There are 100 series per cell, except for
whittle with m <= 32, which uses the first 10 because each of its estimates
takes long there. Columns:

    generator,h,n,m,estimator,reps,ok,mean,bias,sd,rmse

For exact fGn the aggregated series is again fGn with the same H, so the
estimates should not depend on m. Davies-Harte is the control. By default, the
library chooses the levels of fbm-sga and 3spg so that their tree covers the
series (32 and 20 here).

## Findings

- **davies-harte** (control): whittle within 0.004 and wavelet within 0.003 of
  H at every m; local-whittle within 0.016 except at H = 0.1 (down to -0.024),
  the lower-boundary effect of that estimator, where some fits fail at large m.
- **paxson**: indistinguishable from exact fGn under whittle (within 0.002)
  and wavelet (within 0.003) at every m and H.
- **arfima** (phi = theta = 0): whittle bias +0.116 at H = 0.1 and -0.067 at
  H = 0.9 for m = 1, shrinking with m (within 0.004 for H >= 0.3 from m = 64);
  local-whittle follows the control. This is the behaviour expected of an
  asymptotically self-similar model.
- **fbm-sga**: whittle reads 0.025 to 0.083 low for H = 0.6 to 0.9, and the
  bias does not shrink with m. The Haar wavelet estimator sees no bias
  (within 0.004), because the generator imposes the fGn variance exactly on
  aligned dyadic blocks, which is what the Haar estimator measures.
- **3spg**: whittle reads high at both ends of the range (+0.107 at H = 0.1,
  +0.037 to +0.050 at H = 0.9) and close to H for 0.5 to 0.7, with little
  dependence on m; wavelet is within 0.008; local-whittle fluctuates with m (up
  to +0.076 at H = 0.9).
- **renewal** (1000 sources): whittle reads low on the raw series (down to
  -0.127) and high for m >= 2 (up to +0.187); the other estimators read high at
  small m. All approach H as m grows, but at H = 0.6 whittle still reads
  +0.046 at m = 1024.
- **msc** (multiscale conditional, q = 16): the largest whittle bias over all
  cells is 0.026, against 0.004 for the control, 0.083 for fbm-sga and 0.107
  for 3spg. For H >= 0.3 it is 0.007. The deviations are at small H: whittle
  reads high at intermediate m (+0.016 at H = 0.1, m = 16), the scale of the
  blocks the generator conditions on, and low at large m (-0.026 at H = 0.1 and
  -0.011 at H = 0.2 for m = 1024). The wavelet estimator behaves in the same way
  (+0.017 to -0.034 at H = 0.1). local-whittle reads down to -0.079 at H = 0.1,
  where up to 62 of the 100 fits fail.

## Sequential generators on a finer grid

`compare-sequential.csv` compares msc with fbm-sga and 3spg, with
davies-harte as the exact reference, on H = 0.05, 0.10, ..., 0.95 (fbm-sga
from 0.5), series of length 65,536, block sizes that are powers of two
(m = 1, 2, 4, 8, 16, 32) and that are not (m = 3, 5, 6, 7, 12, 24). It is
the data of Figure 3 of the paper. Each line of the study is one call:

    # whittle and wavelet, 50 series per H (generators only)
    testh_aggregation msc 0.05 65536 50 1 1,2,4,8,16,32,3,5,6,7,12,24 whittle,wavelet
    # vt and dfa, 200 series per H (generators and davies-harte)
    testh_aggregation msc 0.05 65536 200 1 1,2,4,8,16,32,3,5,6,7,12,24 vt,dfa
    # local-whittle, 100 series per H (generators and davies-harte)
    testh_aggregation msc 0.05 65536 100 1 1,2,4,8,16,32,3,5,6,7,12,24 local-whittle
    # whittle reference, 50 series per H
    testh_aggregation davies-harte 0.05 65536 50 1 1,2,4,8,16,32,3,5,6,7,12,24 whittle

Largest distance from the davies-harte mean, averaged over the six block sizes
of each kind (power-of-two / other scales). A single block size can differ more:
for msc under whittle, up to 0.017 (H = 0.05, m = 7), and its largest whittle bias
on this grid is 0.018:

| estimator | msc | fbm-sga | 3spg |
| --- | --- | --- | --- |
| whittle | 0.011 / 0.014 | 0.084 / 0.020 | 0.129 / 0.109 |
| vt | 0.008 / 0.010 | 0.006 / 0.010 | 0.059 / 0.053 |
| dfa | 0.004 / 0.005 | 0.020 / 0.011 | 0.105 / 0.077 |
| local-whittle (H >= 0.2) | 0.008 / 0.011 | 0.012 / 0.012 | up to 0.053 |

vt reads up to 0.10 low at large H even on davies-harte; like the Haar
wavelet it measures dyadic block variances and cannot tell fbm-sga from
exact fGn. local-whittle often hits its lower search bound at H <= 0.10.
wavelet rates fbm-sga within 0.006 and 3spg within 0.022 of H.
