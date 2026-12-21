#!/bin/sh
# Runs the Monte Carlo grid used in the paper and writes CSV to stdout.
#
#   tools/run_benchmark.sh BENCH_BINARY estimators|generators [N...] > out.csv
#
# estimators: Davies-Harte fGn (exact), H = 0.1..0.9, every estimator,
#   500 replications per cell; mle only for n <= 2048 (O(n^2) likelihood).
# generators: every generator at n = 2048, H = 0.1..0.9 where the
#   generator accepts it, scored by whittle, local-whittle and wavelet,
#   200 replications per cell.
# Cells run in parallel on all cores (JOBS overrides); DIV=10 divides the
# replication counts by 10 for a quick run. Seeds start at 1 in
# every cell, so reruns reproduce the file exactly.
set -eu
BIN=$1
MODE=$2
shift 2
JOBS=${JOBS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 2)}
DIV=${DIV:-1}  # divide every replication count by DIV (quick runs)
HS="0.1 0.2 0.3 0.4 0.5 0.6 0.7 0.8 0.9"
ALL="rs,vt,amt,ebp,heaf,higuchi,dfa,periodogram,whittle,local-whittle,gph,wavelet"

jobs () {
	if [ "$MODE" = estimators ]; then
		NS=${*:-"512 2048 8192 32768"}
		for n in $NS; do
			for h in $HS; do
				if [ "$n" -le 2048 ]; then est="$ALL,mle"; else est=$ALL; fi
				echo "davies-harte $h $n $((500 / DIV)) 1 $est"
			done
		done
	else
		for g in gaussian renewal fbm-sga 3spg hosking paxson davies-harte cholesky arfima; do
			for h in $HS; do
				case $g in
					gaussian) [ "$h" = 0.5 ] || continue ;;
					renewal) awk "BEGIN{exit !($h > 0.5)}" || continue ;;
					fbm-sga) awk "BEGIN{exit !($h >= 0.5)}" || continue ;;
				esac
				echo "$g $h 2048 $((200 / DIV)) 1 whittle,local-whittle,wavelet"
			done
		done
	fi
}

"$BIN" --header
jobs "$@" | xargs -P "$JOBS" -L 1 "$BIN" | sort -t, -k1,1 -k3,3n -k2,2n -k4,4
