# TestH

*TestH* is an ANSI C library implementing several pseudo-random number generators (PRNGs) for **self-similar sequences** and several **Hurst parameter** estimators (also known as the Hurst exponent) described in the literature. It is an on-going research and development project, whose main objective is to provide researchers with the means to estimate the Hurst parameter and to generate sequences with the self-similarity property embedded in the data. It represents an effort to integrate the different methods in a normalized and comprehensive manner in a single software package, which is not found in other tools.

*TestH* provides a friendly API that allows writing customized programs with ease and few programming skills. The library provides generic methods to instantiate processes (by means of any of the generators or by reading data files), compute statistical information, and submit the processes to estimators of the Hurst parameter while pretty-printing the output. 

*TestH* has been written for researchers and for research purposes. With that in mind, the library can be used in a wide array of research fields.

The [user manual](userManual.pdf) covers installation, every function and its
arguments, the choice of method and parameters, and worked examples in C and
Python. The programs in [examples](examples) and
[python/examples](python/examples) come with their expected output.

# Array interface

`testh.h` is the recommended entry point. Its functions work on plain `double`
arrays that the caller owns, return a status code instead of exiting, print
nothing, and take an explicit seed, so the same call always gives the same
series.

```c
#include <stdio.h>
#include <stdlib.h>
#include "testh.h"

int main (void) {
  size_t n = 1 << 16;
  double *x = malloc (n * sizeof (double));
  th_result r;

  th_status st = th_generate (TH_GEN_DAVIES_HARTE, 0.8, n, TH_FGN, 42, NULL, x);
  if (st != TH_OK) { fprintf (stderr, "%s\n", th_status_message (st)); return 1; }

  for (int e = TH_EST_RS; e <= TH_EST_PERIODOGRAM; e++) {
    st = th_estimate ((th_estimator) e, x, n, TH_FGN, NULL, &r);
    if (st == TH_OK)
      printf ("%-12s H = %.3f\n", th_estimator_name ((th_estimator) e), r.h);
    else
      printf ("%-12s %s\n", th_estimator_name ((th_estimator) e), th_status_message (st));
  }
  free (x);
  return 0;
}
```

Pass `NULL` for the options to use the defaults, or start from
`th_gen_default_options ()` / `th_est_default_options ()` and change single
fields (number of renewal sources, aggregation scales, moment order). Input to
`th_estimate` may be fGn (`TH_FGN`) or its path (`TH_FBM`).

Methods available through `testh.h`:

| Generators (`th_generator`) | Estimators (`th_estimator`) |
| --- | --- |
| `TH_GEN_GAUSSIAN` white noise | `TH_EST_RS` rescaled range |
| `TH_GEN_RENEWAL` aggregated Pareto on/off renewals | `TH_EST_VT` variance-time |
| `TH_GEN_FBM_SGA` fBm sequential generation (Inácio) | `TH_EST_AMT` absolute moments |
| `TH_GEN_3SPG` simple self-similar generator (Inácio) | `TH_EST_EBP` embedded branching process |
| `TH_GEN_HOSKING` exact, Durbin-Levinson | `TH_EST_HEAF` lag-1 autocorrelation |
| `TH_GEN_PAXSON` spectral synthesis | `TH_EST_HIGUCHI` Higuchi |
| `TH_GEN_DAVIES_HARTE` exact circulant embedding | `TH_EST_DFA` detrended fluctuation analysis |
| `TH_GEN_CHOLESKY` exact, dense Cholesky | `TH_EST_PERIODOGRAM` periodogram slope |
| `TH_GEN_ARFIMA` ARFIMA(1, d, 1) | `TH_EST_WHITTLE` Whittle (SE) |
| `TH_GEN_MSC` multiscale conditional (new, approximate, any H, O(n log n)) | `TH_EST_LOCAL_WHITTLE` local Whittle (SE) |
| | `TH_EST_GPH` Geweke-Porter-Hudak (SE) |
| | `TH_EST_WAVELET` Abry-Veitch (SE) |
| | `TH_EST_MLE` exact Gaussian likelihood (SE) |

Estimators marked SE also fill `th_result.se`.

## Streaming

Four generators, `TH_GEN_MSC`, `TH_GEN_FBM_SGA`, `TH_GEN_3SPG` and
`TH_GEN_GAUSSIAN`, can hand out a series a few values at a time, without fixing
its length:

```c
th_stream *s;
double v[256];
if (th_stream_open (&s, TH_GEN_MSC, 0.8, TH_FGN, 42, NULL) == TH_OK) {
  while (more_needed)
    th_stream_next (s, v, 256);   /* the next 256 values; 1 also works */
  th_stream_close (s);
}
```

A stream gives the same values as `th_generate` with the same seed and options,
however it is split into calls. Each stream has its own random numbers, so
several can be open at once, also in different threads.

With `NULL` options a stream uses `th_stream_default_options ()`, which differs
from the defaults of `th_generate` because the length is unknown:

- `TH_GEN_FBM_SGA` and `TH_GEN_3SPG` use 32 levels, the most they accept.
  `th_generate` chooses the levels from the length instead, so that they cover
  the series. fBm-SGA starts afresh, independent of the past, every 2^levels
  values, about 4.3 billion here. 0 levels, the choice from the length, is refused.
- `TH_GEN_MSC` looks back over the last 2^20 values instead of the whole past. It
  keeps them in memory (8 MB), and beyond them its correlation decays much faster
  than that of fGn, so choose a window several times longer than the scales of
  interest. Set `msc_window_log2` for another window; 0, the whole past, is refused.

`TH_GEN_MSC` is approximate. Its variance and autocorrelation are close to those of
fGn, but sums that begin at the first value are less accurate: the variance of the
sum of the first 1024 values is 1.56 times that of fGn at H = 0.1 and 0.90 times at
H = 0.8. For later blocks of 1024 values the ratio is within 2% of 1 for H = 0.6 to
0.8 and within 9% at H = 0.1. If the cumulative sum from the start matters, as in a
path, discard an initial part of the series. The [user manual](userManual.pdf) has a
table of these errors.

The other generators need the length in advance, or their cost per value grows
with it, and return `TH_EINVAL`.

## Log-log points and R²

Eight estimators read H off the slope of a line on logarithmic scales: `rs`,
`vt`, `amt`, `higuchi`, `dfa`, `periodogram`, `gph` and `wavelet`. For these,
`th_result.r2` holds the coefficient of determination of the fit, and
`th_estimate_loglog` also returns the points and the line:

```c
th_loglog ll;
if (th_estimate_loglog (TH_EST_DFA, x, n, TH_FGN, NULL, &r, &ll) == TH_OK) {
  for (size_t i = 0; i < ll.n; i++)
    printf ("%g %g %g\n", ll.x[i], ll.y[i], ll.weight[i]);
  printf ("# y = %g + %g x, R2 = %g\n", ll.intercept, ll.slope, ll.r2);
  th_loglog_free (&ll);
}
```

`x` and `y` are already logarithms, so plot them on linear axes; `testh.h`
lists what they are for each estimator and how H follows from the slope. A
`weight` of 0 marks a point that was computed but lies outside the fitted range.
The other estimators fit no line: they give `n = 0` and an R² of NaN.

R² says how close the points are to the line, not how accurate H is, and it
should not be used to rank estimators. Mean R² over 100 exact fGn series of
4096 points, with the root mean square error of H in brackets:

| H | `dfa` | `higuchi` | `gph` | `wavelet` |
| --- | --- | --- | --- | --- |
| 0.3 | 0.992 (0.021) | 1.000 (0.077) | 0.085 (0.043) | 0.960 (0.016) |
| 0.5 | 0.995 (0.023) | 1.000 (0.081) | 0.004 (0.044) | 0.142 (0.016) |
| 0.8 | 0.996 (0.028) | 1.000 (0.070) | 0.177 (0.044) | 0.981 (0.017) |

- For `periodogram`, `gph` and `wavelet` the slope is zero at H = 0.5, so R²
  goes to 0 there even when the fit is good. Single periodogram ordinates are
  also very noisy, which keeps R² low at every H.
- `higuchi` fits few points (4 at n = 4096) on a smooth curve, so its R² is
  close to 1 whatever the error of H.
- Within one estimator, a low R² or a visible bend in the points is a useful
  warning that the series does not scale over the chosen range.

The process-based interface below (`proc.h`, `gen.h`, `est.h`) is still
available and is what the array interface is built on.

# Python

The `testh` Python package wraps the same C core (`testh.h`), so the same
seed gives the same series in C and in Python.

```
pip install .            # from a clone; builds the C library and the bindings
```

```python
import testh

x = testh.generate("davies-harte", h=0.8, n=4096, seed=42)    # NumPy array
for name in testh.estimators():
    try:
        r = testh.estimate(name, x)
        print(f"{name:14s} H = {r.h:.3f}  SE = {r.se:.3f}")
    except (ValueError, RuntimeError) as err:
        print(f"{name:14s} {err}")
```

`testh.generate (method, h, n, signal="fgn"|"fbm", seed=..., ...)` returns a
NumPy array, and `testh.estimate (method, x, signal=..., ...)` returns
`Estimate(h, se, r2, loglog)`, where `se` and `r2` are NaN for estimators that
do not give them. With `loglog=True` the result also carries the log-log points
and the fitted line:

```python
import matplotlib.pyplot as plt

r = testh.estimate("dfa", x, loglog=True)
f = r.loglog                            # x, y, weight, slope, intercept, r2
plt.plot(f.x, f.y, "o")
plt.plot(f.x, f.intercept + f.slope * f.x)
plt.title(f"DFA: H = {r.h:.3f}, R² = {r.r2:.3f}")
```

`testh.Stream (method, h, seed=..., ...)` is the streaming version: `read (n)`
returns the next `n` values, and `next (s)` or a `for` loop gives them one at a time:

```python
s = testh.Stream("msc", h=0.8, seed=42)
first = s.read(1000)
value = next(s)
```

Invalid arguments raise `ValueError`. `mle` costs O(n^2) per likelihood
evaluation (about 0.4 s at n = 4096, minutes at n = 65536). Except for streams, the C core keeps global
state, so calls must not run concurrently from several threads.

# Process interface

The original interface (`proc.h`, `gen.h`, `est.h`) prints a report of every
step. [examples/process.c](examples/process.c) generates a *fractional Brownian
motion* (fBm) process, takes its increments, aggregates them and estimates the
Hurst parameter. It ends the program on invalid arguments; new code should use
the array interface.

# Building

TestH builds with CMake 3.16 or later and any C11 compiler.

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build
```

This produces the library `libtesth`, the example programs in `build/examples` and the test suite, which also compares the output of the examples with the expected one (`ctest --test-dir build -R example`). Useful options:

* `-DTESTH_SANITIZE=ON` builds with AddressSanitizer and UBSan;
* `-DTESTH_STRICT=ON` rejects warnings and anything that is not standard C11;
* `-DTESTH_BUILD_EXAMPLES=OFF` and `-DTESTH_BUILD_TESTS=OFF` leave parts out;
* `-DBUILD_SHARED_LIBS=ON` builds a shared library;
* `cmake --install build --prefix <dir>` installs the headers under `include/testh` and a CMake package (`find_package(TestH)`, target `TestH::testh`).

`make`, `make check` and `make manual` are shortcuts; the last one rebuilds `userManual.pdf` from `userManual/` with LaTeX.

# Reproducibility

Call `rng_Seed (uint64_t seed)` before generating to make every draw reproducible. Without it the generator is seeded from the `TESTH_SEED` environment variable when set, and from the clock otherwise. The uniform generator is xoshiro256\*\*.

# Status

TestH is being modernised. Known defects in the 2018 code are listed in [docs/known-defects.md](docs/known-defects.md); the tests that show them are expected to fail until each is fixed.

# License

TestH is released under the [MIT License](LICENSE).

# References and Materials

For detailed information about *TestH*, please refer to the following publications:

* Diogo A. B. Fernandes, Miguel Neto, Liliana F. B. Soares, Mário M. Freire, and Pedro R. M. Inácio. [*A Tool for Estimating the Hurst Parameter and for Generating Self-Similar Sequences*](http://dl.acm.org/citation.cfm?id=2685657). In Proc. of the 46th Summer Computer Simulation Conference (SCSC) (part of the Summer Simulation Multi-Conference (SummerSim)), pages 1-8, Monterey, CA, USA, Jul. 6–10 2014. SCS. Acceptance ratio: 69%.
* Diogo A. B. Fernandes, Miguel Neto, Liliana F. B. Soares, Mário M. Freire, and Pedro R. M. Inácio. [*On the Self-Similarity of Traffic Generated by Network Traffic Simulators*](https://www.researchgate.net/publication/274953756_On_the_Self-Similarity_of_Traffic_Generated_by_Network_Traffic_Simulators). In Mohammad S. Obaidat, Faouzi Zarai, and Petros Nicopolitidis, editors, Modeling and Simulation of Computer Networks and Systems, pages 285-311. Elsevier, 2015.

For a more detailed insight about self-similarity and the Hurst Parameter, please consider the following references:

* Pedro R. M. Inácio, [*Study of the Impact of Intensive Attacks in the Self-Similarity Degree of the Network Traffic in Intra-Domain Aggregation Points*](http://www.di.ubi.pt/~mario/files/PhDThesis-PedroInacio.pdf), Ph.D. Thesis, Ph.D. in Computer Science and Engineering, Department of Computer Science, University of Beira Interior, Covilhã, December, 2009. 
* Pedro R. M. Inácio, Branka Lakic, Mário M. Freire, Manuela Pereira, and Paulo P. Monteiro, [*The Design and Evaluation of the Simple Self-Similar Sequences Generator*](http://www.sciencedirect.com/science/article/pii/S0020025509003429), Elsevier Information Sciences, Vol. 179, No. 23, pages 4029-4045, 2009. ISI Impact Factor (2009): 3.291.
* Pedro R. M. Inácio, Mário M. Freire, Manuela Pereira, and Paulo P. Monteiro, [*Fast Synthesis of Persistent Fractional Brownian Motion*](http://dl.acm.org/citation.cfm?id=2133395), ACM Transactions on Modelling and Computer Simulation (TOMACS), 22(2): Article 11, 21 pages, March 2012. ISSN 1049-3301. ISI Impact Factor (2011): 1.114.
