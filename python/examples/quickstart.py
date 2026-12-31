"""Generates 4096 values of fractional Gaussian noise with H = 0.8 and
estimates H with every estimator. Prints the same as quickstart.c."""
import math

import testh


def show(v):
    return "       -" if math.isnan(v) else f"  {v:6.3f}"


x = testh.generate("davies-harte", 0.8, 4096, seed=42)
print(f"{'estimator':14s}       H      SE      R2")
for name in testh.estimators():
    try:
        r = testh.estimate(name, x)
        print(f"{name:14s}" + show(r.h) + show(r.se) + show(r.r2))
    except (ValueError, RuntimeError) as err:
        print(f"{name:14s}  {err}")
