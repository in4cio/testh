#!/bin/sh
# Runs the aggregation-scale study used in the paper and writes CSV to stdout.
#
#   tools/run_aggregation.sh AGGREGATION_BINARY > out.csv
#
# Every generator at n = 65536, H = 0.1..0.9 where the generator accepts
# it, 100 replications per cell; aggregation block sizes m = 1, 2, ..., 64
# (aggregated lengths 65536 down to 1024); scored by whittle,
# local-whittle and wavelet, the estimators validated on exact fGn.
# Davies-Harte is the exact reference; msc is the new generator. Cells run in parallel on all cores
# (JOBS overrides); seeds start at 1 in every cell. DIV=5 divides the
# replication count by 5 for a quick run.
set -eu
BIN=$1
JOBS=${JOBS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 2)}
DIV=${DIV:-1}  # divide the replication count by DIV (quick runs)
HS="0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9"
MS="1,2,4,8,16,32,64"
EST="whittle,local-whittle,wavelet"

jobs () {
	for g in davies-harte paxson arfima fbm-sga 3spg renewal msc; do
		for h in $HS; do
			case $g in
				renewal) awk "BEGIN{exit !($h > 0.5)}" || continue ;;
				fbm-sga) awk "BEGIN{exit !($h >= 0.5)}" || continue ;;
			esac
			echo "$g $h 65536 $((100 / DIV)) 1 $MS $EST"
		done
	done
}

"$BIN" --header
jobs | xargs -P "$JOBS" -L 1 "$BIN"
