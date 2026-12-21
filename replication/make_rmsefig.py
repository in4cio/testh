#!/usr/bin/env python3
"""Figure 1 of the paper: RMSE of every estimator against n at H = 0.7.

usage: make_rmsefig.py estimators.csv OUT.tex     (then: pdflatex OUT.tex)
"""
import csv
import sys

rows = [r for r in csv.DictReader(open(sys.argv[1])) if r["h"] == "0.70"]
NAMES = {"vt": "VT", "amt": "AMT", "higuchi": "Higuchi", "ebp": "EBP",
         "periodogram": "Periodogram", "gph": "GPH",
         "local-whittle": "Local Whittle", "dfa": "DFA", "rs": "R/S",
         "wavelet": "Wavelet", "heaf": "HEAF", "whittle": "Whittle",
         "mle": "Exact MLE"}
GAP = 1.175   # minimum ratio between consecutive labels on the log axis

series = {}
for r in rows:
    if int(r["ok"]) > 0:
        series.setdefault(r["estimator"], []).append((int(r["n"]), float(r["rmse"])))
for v in series.values():
    v.sort()

w512 = dict(series["whittle"])[512]
out = [r"""\documentclass{standalone}
\usepackage{lmodern}
\usepackage{pgfplots}
\pgfplotsset{compat=1.18}
\definecolor{accent}{RGB}{38,110,200}
\begin{document}
\tikzset{lab/.style={anchor=west,font=\scriptsize,text=black!70},accentlab/.style={text=accent,font=\scriptsize\bfseries}}
\begin{tikzpicture}
\begin{loglogaxis}[width=11cm,height=9.5cm,xmin=400,xmax=40000,ymin=0.002,ymax=0.4,
  xtick={512,2048,8192,32768},xticklabels={512,2048,8192,32768},
  ytick={0.003,0.01,0.03,0.1,0.3},yticklabels={0.003,0.01,0.03,0.1,0.3},
  xlabel={Series length $n$},ylabel={RMSE of $\hat H$},
  ymajorgrids,grid style={gray!20},axis lines*=left,clip=false,
  tick label style={font=\small},label style={font=\small},
  othline/.style={gray!60,mark=*,mark size=1pt,line width=0.6pt},
  accline/.style={accent,mark=*,mark size=1.6pt,line width=1.4pt},
  refline/.style={black!70,dashed,line width=0.7pt}
]""",
       r"\addplot[refline,domain=512:32768,samples=2] {%.6f*sqrt(512/x)};" % w512]
for e, pts in sorted(series.items()):
    if e != "whittle":
        out.append(r"\addplot[othline] coordinates {%s};" %
                   " ".join("(%d,%.5f)" % p for p in pts))
out.append(r"\addplot[accline] coordinates {%s};" %
           " ".join("(%d,%.5f)" % p for p in series["whittle"]))

# right-hand labels at n = 32768, spread so that they do not overlap
ends = sorted(((pts[-1][1], e) for e, pts in series.items() if pts[-1][0] == 32768),
              reverse=True)
y = None
for v, e in ends:
    y = v if y is None else min(v, y / GAP)
    style = "lab,accentlab" if e == "whittle" else "lab"
    out.append(r"\node[%s] at (axis cs:42000,%.5f) {%s %.4f};" % (style, y, NAMES[e], v))
if "mle" in series:
    n, v = series["mle"][-1]
    out.append(r"\node[lab,anchor=north] at (axis cs:%d,%.5f) {%s %.4f};" % (n, v * 0.72, NAMES["mle"], v))
out.append(r"\node[lab,anchor=north] at (axis cs:8192,%.5f) {$n^{-1/2}$ rate from Whittle at $n = 512$};"
           % (w512 * 0.5 * 0.31))
out.append(r"""\end{loglogaxis}
\end{tikzpicture}
\end{document}""")
open(sys.argv[2], "w").write("\n".join(out) + "\n")
