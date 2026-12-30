#!/bin/sh
# Replication script for
#   Inácio, Fernandes and Ramos, "TestH: Generating Self-Similar Sequences
#   and Estimating the Hurst Parameter in C and Python", in preparation for
#   ACM Transactions on Mathematical Software.
#
# Rebuilds TestH, runs its test suites, reruns the computations of
# Sections 7 to 10 of the paper and regenerates their tables and figures:
#
#   Section 7, usage examples   -> output-MODE/usage-c.txt, usage-python.txt
#   Table 5 (variability)       -> output-MODE/tab-theory.tex       from estimators.csv
#   Table 6 (bias/RMSE)         -> output-MODE/tab-accuracy.tex     from estimators.csv
#   Figure 1 (RMSE against n)   -> output-MODE/fig-rmse.pdf         from estimators.csv
#   Figure 2 (aggregation)      -> output-MODE/fig-aggregation.pdf  from aggregation.csv
#   Table 7 (MSC autocorrelation) -> output-MODE/tab-msc-acf.tex
#   Section 10 timings          -> output-MODE/timing.txt
#   Figure 3 (MSC vs fBm-SGA, 3SPG) -> output-MODE/fig-compare.pdf  from compare-sequential.csv
#
# Tables 1 to 3 describe the software and contain no computed results. The R^2
# table (Table 4) and the application (Section 11) are not covered here.
#
# Usage, from the top of the TestH source tree:
#
#   sh replication/replicate.sh          # full run, about 1 hour 35 minutes on 4 cores
#   sh replication/replicate.sh quick    # 1/10 of the replications, about 10 minutes
#
# The full run reproduces the CSV files in docs/benchmark and docs/aggregation
# exactly (seeds are fixed in every cell; the 'seconds' column of the
# benchmark is a timing). The quick run gives the same tables and figures up
# to Monte Carlo error. Timings depend on the machine. Requirements: a C99
# compiler, CMake >= 3.15, Python >= 3.10 with pip (NumPy, nanobind and
# scikit-build-core are installed by pip), and, for the figures, pdflatex
# with pgfplots. JOBS=k limits the number of parallel processes.
set -eu
MODE=${1:-full}
case $MODE in
	full) DIV=1 ;;
	quick) DIV=10 ;;
	*) echo "usage: $0 [full|quick]" >&2; exit 2 ;;
esac
export DIV
ROOT=$(cd "$(dirname "$0")/.." && pwd)
R=$ROOT/replication
OUT=$R/output-$MODE
B=$ROOT/build-replication
mkdir -p "$OUT"
cd "$ROOT"
log () { printf '\n== %s  (%s)\n' "$1" "$(date '+%H:%M:%S')"; }
start=$(date +%s)

log "Build the C library in Release mode and run its tests"
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release > "$OUT/build.log" 2>&1
cmake --build "$B" -j "${JOBS:-4}" >> "$OUT/build.log" 2>&1
(cd "$B" && ctest --output-on-failure) | tail -3

log "Install the Python package and run its tests"
python3 -m pip install --quiet ".[test]" > "$OUT/pip.log" 2>&1
(cd "$R" && python3 -m pytest -q "$ROOT/python/tests") | tail -1

log "Section 7: usage examples"
cc -O2 -std=c99 -I include "$R/usage.c" -L "$B" -ltesth -lm -o "$B/usage"
"$B/usage" | tee "$OUT/usage-c.txt"
python3 "$R/usage.py" > "$OUT/usage-python.txt"
if sed '$d' "$OUT/usage-python.txt" | cmp -s - "$OUT/usage-c.txt"; then
	echo "C and Python print the same estimates"
else
	echo "WARNING: C and Python estimates differ"
fi

log "Section 8: estimators on exact fGn (Tables 5, 6 and Figure 1)"
sh tools/run_benchmark.sh "$B/testh_benchmark" estimators > "$OUT/estimators.csv"
python3 "$R/make_tables.py" "$OUT/estimators.csv" "$OUT"
python3 "$R/make_rmsefig.py" "$OUT/estimators.csv" "$OUT/fig-rmse.tex"
python3 "$R/compare_csv.py" "$OUT/estimators.csv" docs/benchmark/estimators.csv

log "Section 9: aggregation study of the generators (Figure 2)"
sh tools/run_aggregation.sh "$B/testh_aggregation" > "$OUT/aggregation.csv"
python3 "$R/make_aggfig.py" "$OUT/aggregation.csv" "$OUT/fig-aggregation.tex"
python3 "$R/compare_csv.py" "$OUT/aggregation.csv" docs/aggregation/aggregation.csv

log "Section 10: MSC autocorrelation (Table 7) and timings"
python3 "$R/msc_acf.py" "$OUT/tab-msc-acf.tex"
python3 "$R/timing.py" | tee "$OUT/timing.txt"

log "Section 10: MSC against fBm-SGA and 3SPG (Figure 3)"
sh tools/run_compare.sh "$B/testh_aggregation" > "$OUT/compare-sequential.csv"
python3 "$R/make_cmpfig.py" "$OUT/fig-compare.tex" whittle,vt,dfa,local-whittle "$OUT/compare-sequential.csv"
python3 "$R/compare_csv.py" "$OUT/compare-sequential.csv" docs/aggregation/compare-sequential.csv

log "Figures"
if command -v pdflatex >/dev/null 2>&1; then
	for f in fig-rmse fig-aggregation fig-compare; do
		(cd "$OUT" && pdflatex -interaction=batchmode "$f.tex" >/dev/null && rm -f "$f.aux" "$f.log" && echo "$OUT/$f.pdf")
	done
else
	echo "pdflatex not found: the figure sources are in $OUT/fig-*.tex"
fi

log "Environment"
{
	uname -srm
	cc --version | head -1
	cmake --version | head -1
	python3 -c 'import sys, numpy, testh; print("Python", sys.version.split()[0], "NumPy", numpy.__version__, "testh", testh.__version__ if hasattr(testh, "__version__") else "")'
} | tee "$OUT/environment.txt"
echo "Done in $(( ($(date +%s) - start) / 60 )) minutes ($MODE run). Results in $OUT"
