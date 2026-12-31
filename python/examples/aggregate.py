"""Estimates H on a series averaged over blocks of m values. Prints the same
as aggregate.c, which explains the result."""
import testh

x = testh.generate("arfima", 0.7, 65536, seed=1, phi=0.3)
print("  m  whittle  wavelet  local-whittle    dfa")
for m in (1, 4, 16, 64):
    y = x[: len(x) // m * m].reshape(-1, m).mean(axis=1)
    h = [testh.estimate(name, y).h for name in ("whittle", "wavelet", "local-whittle", "dfa")]
    print(f"{m:3d}  {h[0]:7.3f}  {h[1]:7.3f}  {h[2]:13.3f}  {h[3]:5.3f}")
