#!/usr/bin/env python3
"""Generation times quoted in Section 10 ("Complexity and speed"):
median wall-clock time per series of n = 65,536 values at H = 0.8, and MSC
at n = 2^20. Times depend on the machine; the paper's machine is given in
the Computational details section.

usage: timing.py > timing.txt
"""
import platform
import statistics
import time

import testh

N = 65536
H = 0.8


def median_time(gen, n, reps):
    ts = []
    for s in range(reps):
        t0 = time.perf_counter()
        testh.generate(gen, h=H, n=n, seed=s + 1)
        ts.append(time.perf_counter() - t0)
    return statistics.median(ts)


print(f"# {platform.platform()}, {platform.processor() or platform.machine()}")
print(f"# median seconds per series, n = {N}, H = {H}")
for gen, reps in (("msc", 21), ("fbm-sga", 21), ("3spg", 21), ("paxson", 21),
                  ("arfima", 11), ("davies-harte", 11), ("renewal", 5),
                  ("hosking", 1)):
    t = median_time(gen, N, reps)
    print(f"{gen:14s} {t * 1000:10.1f} ms")
t = median_time("msc", 1 << 20, 5)
print(f"{'msc n=2^20':14s} {t * 1000:10.1f} ms")
