"""Section 7 of the paper, Python version of usage.c."""
import testh

x = testh.generate("davies-harte", h=0.8, n=4096, seed=42)
for name in testh.estimators():
    r = testh.estimate(name, x)
    print(f"{name:14s} H = {r.h:.3f}  SE = {r.se:.3f}")

y = testh.generate("arfima", 0.7, 1000, phi=0.5, seed=1)
print(testh.estimate("gph", y, bandwidth=0.6))
