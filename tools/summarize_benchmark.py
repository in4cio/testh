#!/usr/bin/env python3
"""Turn benchmark CSV (tools/run_benchmark.sh) into Markdown tables.

usage: summarize_benchmark.py estimators.csv [generators.csv] > summary.md

Estimator tables: bias and RMSE per estimator over H, one table per n;
SE coverage for the estimators that report a standard error; mean time.
Generator table: mean Whittle estimate per generator over H at n = 4096.
"""
import csv
import math
import sys
from collections import defaultdict


def load(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def fmt(v, digits=3):
    v = float(v)
    return "n/a" if math.isnan(v) else f"{v:+.{digits}f}" if digits == 3 else f"{v:.{digits}f}"


def grid(rows, key, value, digits=3, signed=True):
    hs = sorted({r["h"] for r in rows}, key=float)
    names = list(dict.fromkeys(r[key] for r in rows))
    cell = {(r[key], r["h"]): r for r in rows}
    out = ["| | " + " | ".join(f"H={h}" for h in hs) + " |",
           "| --- |" + " --- |" * len(hs)]
    for nm in names:
        vals = []
        for h in hs:
            r = cell.get((nm, h))
            if r is None:
                vals.append("")
                continue
            v = float(r[value])
            fails = int(r["reps"]) - int(r["ok"])
            s = "n/a" if math.isnan(v) else (f"{v:+.{digits}f}" if signed else f"{v:.{digits}f}")
            if fails:
                s += f" ({fails} fail)"
            vals.append(s)
        out.append(f"| {nm} | " + " | ".join(vals) + " |")
    return "\n".join(out)


def main():
    est = load(sys.argv[1])
    by_n = defaultdict(list)
    for r in est:
        by_n[int(r["n"])].append(r)
    reps = est[0]["reps"]
    print(f"# Estimator benchmark\n\nExact fGn (Davies-Harte), {reps} replications per cell, "
          "default options. A cell shows how many replications failed when any did.\n")
    for n in sorted(by_n):
        rows = by_n[n]
        print(f"## n = {n}\n\n### Bias\n\n{grid(rows, 'estimator', 'bias')}\n")
        print(f"### RMSE\n\n{grid(rows, 'estimator', 'rmse', signed=False)}\n")
        se_rows = [r for r in rows if not math.isnan(float(r["coverage95"]))]
        if se_rows:
            print("### Coverage of H ± 1.96 SE (nominal 0.95)\n\n"
                  f"{grid(se_rows, 'estimator', 'coverage95', digits=2, signed=False)}\n")
        t = defaultdict(list)
        for r in rows:
            t[r["estimator"]].append(float(r["seconds"]))
        print("### Mean time per estimate\n\n| estimator | ms |\n| --- | --- |")
        for nm, v in t.items():
            print(f"| {nm} | {1000 * sum(v) / len(v):.2f} |")
        print()
    if len(sys.argv) > 2:
        gens = load(sys.argv[2])
        print("# Generator benchmark\n\n"
              f"Each generator at n = {gens[0]['n']}, {gens[0]['reps']} replications per "
              "cell, scored by three estimators. Whittle assumes the exact fGn "
              "spectrum at all frequencies; local Whittle and the wavelet estimator "
              "look only at the low-frequency scaling. A generator whose series "
              "scale correctly but whose short-range correlation differs from fGn "
              "(ARFIMA, fbm-sga, 3spg) therefore shows bias under Whittle and little "
              "under the other two. For reference, on exact fGn at n = 2048 the "
              "Whittle and wavelet estimators are within 0.002 of H, while local "
              "Whittle ranges from -0.027 at H = 0.1 to +0.005 at H = 0.9 (see the "
              "estimator tables).\n")
        for est in ("whittle", "local-whittle", "wavelet"):
            rows = [r for r in gens if r["estimator"] == est]
            print(f"## Bias of the mean {est} estimate\n")
            print(grid(rows, "generator", "bias"))
            print()


if __name__ == "__main__":
    main()
