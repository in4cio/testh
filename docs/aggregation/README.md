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
  local-whittle within 0.014 of H at every m. This is the behaviour expected of an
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
  H = 0.1). Largest whittle bias over all cells up to m = 64: 0.017, against
  0.005 for the control, 0.083 for fbm-sga and 0.108 for 3spg. Larger blocks
  are covered in the next section.

## Larger block sizes

`aggregation-long.csv` extends the study to m = 64, 128, 256, 512 and 1024, on
100 series of 1,048,576 values with the same generators, values of H and
estimators, so that at least 1024 values remain after the aggregation. It is
the output of

    tools/run_aggregation_long.sh build/testh_aggregation > docs/aggregation/aggregation-long.csv

By default, the library chooses the levels of fbm-sga and 3spg so that their
tree covers the series (32 and 20 here, 16 for 65,536 values).

- **msc**: whittle reads low at small H and large m, down to -0.026 at H = 0.1
  and m = 1024, which is the largest whittle bias of msc over both files
  (0.004 for the control in this one). It is at most -0.011 at H = 0.2 and
  within 0.004 for H >= 0.3 (within 0.007 over both files). The wavelet
  estimator behaves in the same way (-0.034 at H = 0.1). local-whittle reads
  down to -0.075 at H = 0.1, where up to 62 of the 100 fits fail.
- **fbm-sga** and **3spg**: the whittle bias remains at large m (-0.083 at
  H = 0.9 and +0.106 at H = 0.1, respectively).
- **arfima** and **renewal** continue to approach H as m grows. renewal still
  reads high under whittle at H = 0.6 (+0.104 at m = 64).
- **davies-harte** and **paxson**: whittle within 0.004 and wavelet within
  0.003 of H at every m.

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
