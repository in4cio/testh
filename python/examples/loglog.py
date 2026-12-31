"""The points behind a variance-time estimate. Prints the same as loglog.c.
To plot them: plt.plot(f.x, f.y, "o")."""
import testh

x = testh.generate("davies-harte", 0.7, 65536, seed=1)
r = testh.estimate("vt", x, scale_min=3, scale_max=10, loglog=True)
f = r.loglog

print("ln size  ln variance  fitted")
for lx, ly in zip(f.x, f.y):
    print(f"{lx:7.3f}  {ly:11.3f}  {f.intercept + f.slope * lx:6.3f}")
print(f"H = 1 + {f.slope:.3f} / 2 = {r.h:.3f}, R2 = {f.r2:.3f}")
