"""One series from each generator, at H = 0.7, with two estimates of H.
Prints the same as generators.c, which explains the differences."""
import testh

print(f"{'generator':14s} whittle  local-whittle")
for name in testh.generators():
    x = testh.generate(name, 0.7, 2048, seed=7, renewal_sources=200, phi=0.3)
    w = testh.estimate("whittle", x)
    lw = testh.estimate("local-whittle", x)
    print(f"{name:14s}  {w.h:6.3f}         {lw.h:6.3f}")
