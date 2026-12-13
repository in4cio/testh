# TestH

*TestH* is an ANSI C library implementing several pseudo-random number generators (PRNGs) for **self-similar sequences** and several **Hurst parameter** estimators (also known as the Hurst exponent) described in the literature. It is an on-going research and development project, whose main objective is to provide researchers with the means to estimate the Hurst parameter and to generate sequences with the self-similarity property embedded in the data. It represents an effort to integrate the different methods in a normalized and comprehensive manner in a single software package, which is not found in other tools.

*TestH* provides a friendly API that allows writing customized programs with ease and few programming skills. The library provides generic methods to instantiate processes (by means of any of the generators or by reading data files), compute statistical information, and submit the processes to estimators of the Hurst parameter while pretty-printing the output. 

*TestH* has been written for researchers and for research purposes. With that in mind, the library can be used in a wide array of research fields.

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
| `TH_GEN_MSC` multiscale conditional (new, any H, linear time) | `TH_EST_LOCAL_WHITTLE` local Whittle (SE) |
| | `TH_EST_GPH` Geweke-Porter-Hudak (SE) |
| | `TH_EST_WAVELET` Abry-Veitch (SE) |
| | `TH_EST_MLE` exact Gaussian likelihood (SE) |

Estimators marked SE also fill `th_result.se`.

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
`Estimate(h, se)`, where `se` is NaN for estimators that do not give one.
Invalid arguments raise `ValueError`. `mle` costs O(n^2) per likelihood
evaluation (about 0.4 s at n = 4096, minutes at n = 65536). The C core keeps global state, so calls
must not run concurrently from several threads.

# Minimal Working Example

Below is a minimal working example showing a *fractional Brownian motion* (fBm) process being generated with a pre-defined target Hurst parameter, which is then transformed to a *fractional Gaussian noise* (fGn) process. Afterwards, the aggregate processes that are needed by the procedure to estimate the Hurst parameter are computed and finally the Variance Time (VT) method is called upon.

```
#include "proc.h"
#include "gen.h"
#include "est.h"
#include "io.h"

// fBm-SGA
#define N		100000
#define H		(double) 0.80
#define S		16

int main (void) {
  TestHVerbosity = TestH_HIGH;

  proc_Process *proc = gen_fBmSequentialGenerationAlgorithm (N, H, S, TestH_fBm);
  proc_FractionalGaussianNoise (proc);
  
  proc_ScalesConfig *conf = proc_CreateScalesConfig (TestH_POW, 7, 11, 2);
  proc_CreateScales (proc, conf);
  proc_PrintProcess (proc);
  
  est_VarianceTime (proc);
  
  proc_DeleteProcess (proc);
  io_PrintDone ();
  return EXIT_SUCCESS;
}

```

# Building

TestH builds with CMake 3.16 or later and any C11 compiler.

```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build
```

This produces the library `libtesth`, the demo program `build/testh_demo` (from `src/test.c`) and the test suite. Useful options:

* `-DTESTH_SANITIZE=ON` builds with AddressSanitizer and UBSan;
* `-DBUILD_SHARED_LIBS=ON` builds a shared library;
* `cmake --install build --prefix <dir>` installs the headers under `include/testh` and a CMake package (`find_package(TestH)`, target `TestH::testh`).

The old `src/Makefile` still works for the demo program.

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
