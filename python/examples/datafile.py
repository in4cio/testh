"""Estimates H for a series in a text file, with 95% confidence intervals.

    python datafile.py [FILE] [OCTAVES]

Prints the same as datafile.c, which describes the file and the output."""
import sys
from pathlib import Path

import numpy as np

import testh

path = sys.argv[1] if len(sys.argv) > 1 else Path(__file__).parent / "data" / "traffic.txt"
last = int(sys.argv[2]) if len(sys.argv) > 2 else 5


def show(what, method, x, **options):
    try:
        r = testh.estimate(method, x, **options)
        print(f"{what:22s} {r.h:.3f}  [{r.h - 1.96 * r.se:.3f}, {r.h + 1.96 * r.se:.3f}]")
    except (ValueError, RuntimeError) as err:
        print(f"{what:22s} {err}")


x = np.loadtxt(path)
print(f"{len(x)} values")
print(f"{'estimator':22s} H      95% interval")
show("whittle", "whittle", x)
show("local-whittle", "local-whittle", x)
for j in range(1, last + 1):
    show(f"wavelet, octaves {j}+", "wavelet", x, scale_min=j)
