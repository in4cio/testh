# Replication materials

These files reproduce the results of Sections 7 to 10 of the paper

> Pedro R. M. Inácio, Diogo A. B. Fernandes and Cristiano D. G. Ramos,
> *TestH: Generating Self-Similar Sequences and Estimating the Hurst
> Parameter in C and Python*, in preparation for ACM Transactions on
> Mathematical Software.

Run from the top of the TestH source tree:

```sh
sh replication/replicate.sh quick   # 1/10 of the replications, about 10 minutes on 4 cores
sh replication/replicate.sh         # full run, about 1 hour 35 minutes on 4 cores
```

Results go to `replication/output-quick/` or `replication/output-full/`.
The logs of both runs on the authors' machine (Linux x86-64, GCC 13.3,
Python 3.13, NumPy 2.5.3, 4 cores) are `replication-quick.log` and
`replication-full.log`.

| Paper | Produced by | Output |
| --- | --- | --- |
| Section 7, usage examples | `usage.c`, `usage.py` | `usage-c.txt`, `usage-python.txt` |
| Table 5, sampling variability against theory | `tools/run_benchmark.sh`, `make_tables.py` | `estimators.csv`, `tab-theory.tex` |
| Table 6, bias and RMSE on exact fGn | `make_tables.py` | `tab-accuracy.tex` |
| Figure 1, RMSE against n | `make_rmsefig.py` | `fig-rmse.pdf` |
| Figure 2, aggregation study | `tools/run_aggregation.sh`, `make_aggfig.py` | `aggregation.csv`, `fig-aggregation.pdf` |
| Table 7, MSC autocorrelation | `msc_acf.py` | `tab-msc-acf.tex` |
| Section 10, generation times | `timing.py` | `timing.txt` |
| Figure 3, MSC against fBm-SGA and 3SPG | `tools/run_compare.sh`, `make_cmpfig.py` | `compare-sequential.csv`, `fig-compare.pdf` |

Tables 1 to 3 describe the software and contain no computed results. The R²
table (Table 4) and the application (Section 11: Tables 8 and 9, Figure 4) are
not covered here.

**Exactness.** Every Monte Carlo cell uses fixed seeds (1 to the number of
replications), and the random numbers come from TestH's own xoshiro256**
generator, so the full run reproduces `docs/benchmark/estimators.csv`,
`docs/aggregation/aggregation.csv` and `docs/aggregation/compare-sequential.csv`
exactly on Linux x86-64 with GCC; `compare_csv.py` checks this and reports
any difference. Other compilers or platforms can differ in the last digits
because of floating-point contraction and library functions. The quick run
uses a tenth of the replications and so differs by Monte Carlo error only.
The timings in `timing.txt` depend on the machine.

**Requirements.** A C99 compiler, CMake 3.15 or later, Python 3.10 or later
with pip (the script installs the `testh` package with NumPy, nanobind and
scikit-build-core), and pdflatex with pgfplots for the figures. `JOBS=k`
limits the number of parallel processes.
