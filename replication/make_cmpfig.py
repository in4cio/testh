# Figure 3: estimated vs expected H for Davies-Harte, MSC, fBm-SGA and 3SPG.
# Usage: make_cmpfig.py OUT.tex whittle,vt,dfa,local-whittle [CSV]
# Review figure: rows = scale sets, columns = estimators. Usage: mkfig2.py OUT.tex est1,est2,...
import csv, sys
rows = list(csv.DictReader(open(sys.argv[3] if len(sys.argv) > 3 else 'compare.csv')))
P = ['1','2','4','8','16','32']; O = ['3','5','6','7','12','24']
gens = [('davies-harte','Davies-Harte (exact fGn)','black!45','o'),
        ('msc','MSC (new)','blue!80!black','*'),
        ('fbm-sga','fBm-SGA','orange!90!black','square*'),
        ('3spg','3SPG','green!50!black','triangle*')]
names = {'whittle':'Whittle','vt':'VT','dfa':'DFA','local-whittle':'Local Whittle'}
ests = sys.argv[2].split(',')
w = {3:'4.6cm',4:'3.65cm'}[len(ests)]
out = [r'''\documentclass{standalone}
\usepackage{lmodern}
\usepackage{pgfplots}
\usepgfplotslibrary{groupplots}
\usetikzlibrary{calc}
\pgfplotsset{compat=1.18}
\begin{document}
\begin{tikzpicture}
\begin{groupplot}[group style={group size=%d by 2, horizontal sep=0.3cm, vertical sep=0.35cm, y descriptions at=edge left, x descriptions at=edge bottom},
  width=%s, height=%s, xmin=0, xmax=1, ymin=0, ymax=1.02,
  xtick={0,0.5,1}, ytick={0,0.5,1}, minor xtick={0.25,0.75}, minor ytick={0.25,0.75},
  tick label style={font=\tiny}, label style={font=\scriptsize}, title style={font=\scriptsize},
  legend style={font=\tiny, draw=none, legend columns=4, column sep=6pt, cells={anchor=west}},
  grid=both, grid style={gray!20}, minor grid style={gray!10}, axis lines*=left]''' % (len(ests), w, w)]
for k,(sc,rl) in enumerate([(P,'$m = 2^k$'),(O,'$m \\ne 2^k$')]):
  for ei,e in enumerate(ests):
    opts=[]
    if k==0: opts.append('title={%s}'%names[e])
    if k==1 and ei==0: opts.append('legend to name=cmpleg')
    if ei==0: opts.append('ylabel={%s: $\\hat H$}'%rl)
    if k==1: opts.append('xlabel={Expected $H$}')
    out.append('\\nextgroupplot[%s]'%','.join(opts))
    out.append('\\addplot[black!60, densely dashed, forget plot] coordinates {(0,0) (1,1)};')
    for g,lab,col,mk in gens:
      pts=[]
      for h in sorted({r['h'] for r in rows if r['generator']==g}):
        v=[float(r['mean']) for r in rows if r['generator']==g and r['h']==h and r['estimator']==e and r['m'] in sc and r['ok']!='0']
        if not v: continue
        m=sum(v)/len(v)
        pts.append('(%s,%.4f) +- (0,%.4f) -= (0,%.4f)'%(h,m,max(v)-m,m-min(v)))
      st='densely dotted, ' if g=='davies-harte' else ''
      out.append('\\addplot[%scolor=%s, mark=%s, mark size=0.8pt, line width=0.45pt, error bars/.cd, y dir=both, y explicit, error bar style={line width=0.3pt, solid}] coordinates {%s};'%(st,col,mk,' '.join(pts)))
      if k==1 and ei==0: out.append('\\addlegendentry{%s}'%lab)
out.append('\\end{groupplot}\n\\node[anchor=north] at ($(group c1r2.south west)!0.5!(group c%dr2.south east)+(0,-0.75cm)$) {\\pgfplotslegendfromname{cmpleg}};\n\\end{tikzpicture}\n\\end{document}' % len(ests))
open(sys.argv[1],'w').write('\n'.join(out))
