#!/usr/bin/env python3
"""Tables 4 and 5 of the paper (accuracy and sampling variability of the
estimators on exact fGn) from docs/benchmark/estimators.csv.

usage: make_tables.py estimators.csv OUTDIR
writes OUTDIR/tab-accuracy.tex and OUTDIR/tab-theory.tex (tabular bodies).
"""
import csv
import math
import os
import sys

rows = list(csv.DictReader(open(sys.argv[1])))
out = sys.argv[2]
cell = {(r["estimator"], float(r["h"]), int(r["n"])): r for r in rows}


def get(e, h, n):
    return cell.get((e, h, n))


def f(r, k):
    return float(r[k])


# -- Table 4: bias/RMSE ------------------------------------------------------
ACC = ["whittle", "mle", "wavelet", "heaf", "dfa", "local-whittle", "gph",
       "higuchi", "amt", "vt", "rs", "periodogram", "ebp"]
lines, notes = [], []
for e in ACC:
    cells = []
    for n in (2048, 32768):
        for h in (0.2, 0.5, 0.8):
            r = get(e, h, n)
            if r is None:
                cells.append("--")
                continue
            ok, reps = int(r["ok"]), int(r["reps"])
            if ok == 0:
                cells.append("none")
                continue
            s = f"${f(r, 'bias'):+.3f}$/{f(r, 'rmse'):.3f}"
            if ok < reps:
                s += f"$^{{{chr(ord('a') + len(notes))}}}$"
                notes.append(f"{e}, n={n}, H={h}: {reps - ok} of {reps} failed")
            cells.append(s)
    lines.append(f"\\code{{{e}}} & " + " & ".join(cells) + r" \\")
with open(os.path.join(out, "tab-accuracy.tex"), "w") as fh:
    fh.write("\n".join(lines) + "\n")
    for k, t in enumerate(notes):
        fh.write(f"% ({chr(ord('a') + k)}) {t}\n")

# -- Table 5: SD, efficiency, beta, SD/reference -----------------------------
NS = (512, 2048, 8192, 32768)
REF = {"whittle": "Fisher information", "mle": "Fisher information",
       "wavelet": "reported SE", "local-whittle": r"$1/(2\sqrt{m})$",
       "gph": r"$\pi/\sqrt{24m}$"}
THEORY = ["whittle", "mle", "wavelet", "local-whittle", "gph", "heaf", "rs",
          "dfa", "vt", "amt", "higuchi", "ebp", "periodogram"]


def sd(e, h, n):
    r = get(e, h, n)
    if r is None or int(r["ok"]) < 2:
        return None
    return f(r, "sd")


def beta(e, h):
    pts = [(math.log(n), -math.log(sd(e, h, n))) for n in NS if sd(e, h, n)]
    if len(pts) < 2:
        return None, False
    mx = sum(p[0] for p in pts) / len(pts)
    my = sum(p[1] for p in pts) / len(pts)
    b = sum((x - mx) * (y - my) for x, y in pts) / sum((x - mx) ** 2 for x, _ in pts)
    partial = len(pts) < len(NS) and e != "mle"
    return b, partial


def reference(e, n):
    h = 0.7
    if e in ("whittle", "mle"):          # asymptotic SD from the Fisher information
        return f(get("whittle", h, n), "mean_se")
    if e == "wavelet":
        return f(get(e, h, n), "mean_se")
    m = math.floor(n ** 0.65)
    if e == "local-whittle":
        return 1 / (2 * math.sqrt(m))
    if e == "gph":
        return math.pi / math.sqrt(24 * m)
    return None


def num(v, fmt):
    return "--" if v is None else format(v, fmt)


lines = []
for e in THEORY:
    c = [REF.get(e, "none")]
    c += [num(sd(e, 0.7, n), ".4f") for n in (2048, 32768)]
    for n in (2048, 32768):
        s, w = sd(e, 0.7, n), sd("whittle", 0.7, n)
        c.append(num(w * w / (s * s) if s else None, ".2f"))
    for h in (0.3, 0.7):
        b, partial = beta(e, h)
        c.append(num(b, ".2f") + ("$^{a}$" if partial and b is not None else ""))
    for n in (512, 2048, 32768):
        s, ref = sd(e, 0.7, n), reference(e, n)
        c.append(num(s / ref if s and ref else None, ".2f"))
    lines.append(f"\\code{{{e}}} & " + " & ".join(c) + r" \\")
with open(os.path.join(out, "tab-theory.tex"), "w") as fh:
    fh.write("\n".join(lines) + "\n")
