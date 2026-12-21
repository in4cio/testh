#!/usr/bin/env python3
"""Table 6 of the paper: sample autocorrelation of MSC against fGn,
Davies-Harte, fBm-SGA and 3SPG (40 series of length 65,536, seeds 1000-1039).

usage: msc_acf.py OUT.tex
"""
import sys

import numpy as np
import testh

LAGS = [1, 2, 3, 4, 8, 16, 17, 64, 256]
N, SEEDS = 65536, range(1000, 1040)


def theory(h, k):
    return 0.5 * (abs(k + 1) ** (2 * h) - 2 * k ** (2 * h) + abs(k - 1) ** (2 * h))


def sample_acf(gen, h):
    """Mean over the series of the lag-k autocorrelation (uncentred, the
    model mean is zero): sum x_i x_{i+k} / (n - k) divided by sum x_i^2 / n."""
    acc = np.zeros(len(LAGS))
    for s in SEEDS:
        x = testh.generate(gen, h=h, n=N, seed=s)
        v = np.dot(x, x) / N
        acc += [np.dot(x[:N - k], x[k:]) / (N - k) / v for k in LAGS]
    return acc / len(SEEDS)


def fmt(v, signed):
    s = f"{v:+.3f}" if signed else f"{v:.3f}"
    return f"${s}$" if signed else s


lines = []
for h, gens in ((0.8, ["davies-harte", "msc", "fbm-sga", "3spg"]),
                (0.3, ["davies-harte", "msc", "3spg"])):
    signed = h < 0.5
    lines.append(f"{h} & fGn (theory) & " +
                 " & ".join(fmt(theory(h, k), signed) for k in LAGS) + r" \\")
    for g in gens:
        lines.append(f"    & \\code{{{g}}} & " +
                     " & ".join(fmt(v, signed) for v in sample_acf(g, h)) + r" \\")
    lines.append(r"\midrule")
lines.pop()
open(sys.argv[1], "w").write("\n".join(lines) + "\n")
