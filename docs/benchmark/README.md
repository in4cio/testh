# Monte Carlo benchmark

Bias, RMSE and standard-error coverage of every estimator, and the H accuracy
of every generator, all through the `testh.h` interface. These files back the
validation section of the paper.

| File | Contents |
| --- | --- |
| `estimators.csv` | Davies-Harte (exact) fGn, H = 0.1 to 0.9, n = 512, 2048, 8192, 32768, 500 replications per cell, every estimator with default options; `mle` only for n ≤ 2048 |
| `generators.csv` | every generator at n = 2048, H = 0.1 to 0.9 where it accepts it, 200 replications, scored by `whittle`, `local-whittle` and `wavelet` |
| `summary.md` | the tables generated from both |

Columns: `generator,h,n,estimator,reps,ok,mean,bias,sd,rmse,mean_se,coverage95,seconds`.
`ok` counts replications that returned an estimate, and the statistics use those
only. `coverage95` is the share with |Ĥ − H| ≤ 1.96 SE.

## Reproduce

```sh
cmake -S . -B build-rel -DCMAKE_BUILD_TYPE=Release && cmake --build build-rel
tools/run_benchmark.sh build-rel/testh_benchmark estimators > docs/benchmark/estimators.csv
tools/run_benchmark.sh build-rel/testh_benchmark generators > docs/benchmark/generators.csv
tools/summarize_benchmark.py docs/benchmark/estimators.csv docs/benchmark/generators.csv > docs/benchmark/summary.md
```

Seeds are fixed (1 to 500 in every cell), so a rerun reproduces the files
exactly on the same platform. The full run took about 35 minutes on 4 cores;
most of that is n = 32768 (Whittle and Higuchi).

## What the numbers show (exact fGn)

- **Whittle and exact MLE** are the most accurate. At n = 512 the MLE's largest
  bias is −0.011 (H = 0.9). Whittle's RMSE is 0.002 to 0.004 at n = 32768.
  Their 95% intervals cover 0.92 to 0.96.
- **Wavelet (Haar)** has a bias of at most 0.003 at every H and n. Its RMSE is
  about twice Whittle's, and coverage is 0.90 to 0.96.
- **Local Whittle and GPH** have a bias below 0.01 for H ≥ 0.3 and n ≥ 2048, and
  read low at smaller H and n (down to −0.063 for GPH at H = 0.1, n = 512). They have the RMSE
  expected of semiparametric methods (0.017 and 0.023 at n = 32768). At
  H = 0.1 and small n, local Whittle often reaches the lower end of its
  search range and reports a failure: 174 of 500 at n = 512 and 54 at
  n = 2048. Among the estimates it does return, its 95% intervals cover 0.85
  to 0.98, and those of GPH 0.88 to 0.96.
- **R/S** is strongly biased away from H ≈ 0.7 (+0.14 at H = 0.1 and −0.05
  at H = 0.9 for n = 32768), because it has no small-sample correction.
- **Variance-time and absolute moments** are biased low at high H (−0.07 at
  H = 0.9, n = 32768).
- **EBP** gives no estimate for H ≤ 0.3 at any n, and fails for most H when
  n ≤ 2048.

## Generators (n = 2048)

- Hosking, Davies-Harte, Cholesky and Paxson are within 0.002 of H under
  Whittle at every H.
- ARFIMA, fbm-sga and 3SPG scale correctly but differ from fGn at short
  lags. Whittle, which assumes the fGn spectrum, is therefore biased on them
  (by up to 0.12). Local Whittle is within 0.02 on all three, except 3SPG at
  H = 0.9 (−0.045). The wavelet estimator agrees on fbm-sga and 3SPG (within
  0.016) but reads ARFIMA high at low H (+0.096 at H = 0.1), because its first
  octaves still see ARFIMA's short-range structure.
- The aggregated renewal process (1000 sources) is biased high under every
  estimator, by +0.03 to +0.19, so its effective H at this length is not the
  target.
