#!/bin/sh
# Runs the comparison of the sequential generators (Figure 3 of the paper)
# and writes CSV to stdout.
#
#   tools/run_compare.sh AGGREGATION_BINARY > compare-sequential.csv
#
# msc, fbm-sga and 3spg, with davies-harte as the exact reference, at
# n = 65536, H = 0.05, 0.10, ..., 0.95 (fbm-sga from 0.5), block sizes
# m = 1, 2, 4, 8, 16, 32 and 3, 5, 6, 7, 12, 24. Replications per H:
# whittle and wavelet 50 (generators; davies-harte whittle only), vt and
# dfa 200, local-whittle 100. Cells run in parallel on all cores (JOBS
# overrides); seeds start at 1 in every cell; DIV=10 divides the
# replication counts by 10 for a quick run.
set -eu
BIN=$1
JOBS=${JOBS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 2)}
DIV=${DIV:-1}
MS="1,2,4,8,16,32,3,5,6,7,12,24"
HS="0.05 0.10 0.15 0.20 0.25 0.30 0.35 0.40 0.45 0.50 0.55 0.60 0.65 0.70 0.75 0.80 0.85 0.90 0.95"

jobs () {
	for g in msc fbm-sga 3spg davies-harte; do
		for h in $HS; do
			if [ "$g" = fbm-sga ]; then awk "BEGIN{exit !($h >= 0.5)}" || continue; fi
			if [ "$g" = davies-harte ]; then
				echo "$g $h 65536 $((50 / DIV)) 1 $MS whittle"
			else
				echo "$g $h 65536 $((50 / DIV)) 1 $MS whittle,wavelet"
			fi
			echo "$g $h 65536 $((200 / DIV)) 1 $MS vt,dfa"
			echo "$g $h 65536 $((100 / DIV)) 1 $MS local-whittle"
		done
	done
}

"$BIN" --header
jobs | xargs -P "$JOBS" -L 1 "$BIN"
