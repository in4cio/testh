#!/bin/sh
# Runs the aggregation-scale study used in the paper (Figure 2) and writes CSV to stdout.
#
#   tools/run_aggregation.sh AGGREGATION_BINARY > aggregation.csv
#
# Every generator at n = 2^20, H = 0.1..0.9 where the generator accepts it,
# and block sizes m = 1, 2, 4, ..., 1024, which leave 1,048,576 to 1024
# values, scored by whittle, local-whittle and wavelet, the estimators
# validated on exact fGn. Davies-Harte is the exact reference. There are 100
# replications per cell, except for whittle with m <= 32, which has 10: it
# takes about 26 s per series there, and its standard deviation is small.
# Seeds start at 1001 in every cell. Cells run in parallel on all cores (JOBS
# overrides); DIV=10 divides the number of replications by 10 for a quick run.
set -eu
BIN=$1
JOBS=${JOBS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 2)}
DIV=${DIV:-1}
HS="0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9"

jobs () {   # replications, block sizes, estimators
	# renewal first, because its cells take the longest
	for g in renewal davies-harte paxson arfima fbm-sga 3spg msc; do
		for h in $HS; do
			case $g in
				renewal) awk "BEGIN{exit !($h > 0.5)}" || continue ;;
				fbm-sga) awk "BEGIN{exit !($h >= 0.5)}" || continue ;;
			esac
			echo "$g $h 1048576 $(($1 / DIV)) 1001 $2 $3"
		done
	done
}

"$BIN" --header
{
	jobs 100 64,128,256,512,1024 whittle,local-whittle,wavelet
	jobs 100 1,2,4,8,16,32 local-whittle,wavelet
	jobs 10 1,2,4,8,16,32 whittle
} | xargs -P "$JOBS" -L 1 "$BIN"
