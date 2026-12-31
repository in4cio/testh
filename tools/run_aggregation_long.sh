#!/bin/sh
# Runs the part of the aggregation study with large block sizes (Figure 2 of
# the paper) and writes CSV to stdout.
#
#   tools/run_aggregation_long.sh AGGREGATION_BINARY > out.csv
#
# The same generators, values of H and estimators as run_aggregation.sh, on
# series of n = 2^20 values and block sizes m = 64, 128, ..., 1024, which leave
# 16,384 to 1024 values; m = 64 is in both studies, to compare them. 100
# replications per cell with seeds from 1001, so that the series are not those
# of run_aggregation.sh. Cells run in parallel on all cores (JOBS overrides);
# DIV=10 divides the replication count by 10 for a quick run.
set -eu
BIN=$1
JOBS=${JOBS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 2)}
DIV=${DIV:-1}
HS="0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9"
MS="64,128,256,512,1024"
EST="whittle,local-whittle,wavelet"

jobs () {
	# renewal first: its cells take the longest
	for g in renewal davies-harte paxson arfima fbm-sga 3spg msc; do
		for h in $HS; do
			case $g in
				renewal) awk "BEGIN{exit !($h > 0.5)}" || continue ;;
				fbm-sga) awk "BEGIN{exit !($h >= 0.5)}" || continue ;;
			esac
			echo "$g $h 1048576 $((100 / DIV)) 1001 $MS $EST"
		done
	done
}

"$BIN" --header
jobs | xargs -P "$JOBS" -L 1 "$BIN"
