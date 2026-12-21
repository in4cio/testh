import csv, sys
rows=list(csv.DictReader(open(sys.argv[1])))
gens=[('paxson','Paxson'),('arfima','ARFIMA'),('fbm-sga','fbm-SGA'),('3spg','3SPG'),('renewal','Renewal'),('msc','MSC (new)')]
ests=[('whittle','Whittle'),('local-whittle','Local Whittle'),('wavelet','Wavelet (Haar)')]
Hs=['0.10','0.20','0.30','0.40','0.50','0.60','0.70','0.80','0.90']
out=[r'''\documentclass{standalone}
\usepackage{lmodern}
\usepackage{pgfplots}
\usepgfplotslibrary{groupplots}
\pgfplotsset{compat=1.18}
\begin{document}
\begin{tikzpicture}
\begin{groupplot}[group style={group size=6 by 3, horizontal sep=0.35cm, vertical sep=0.9cm, y descriptions at=edge left, x descriptions at=edge bottom},
  width=3.75cm, height=4.4cm, xmin=-0.3, xmax=6.3, ymin=-0.2, ymax=0.25,
  xtick={0,2,4,6}, xticklabels={1,4,16,64},
  ytick={-0.2,-0.1,0,0.1,0.2},
  tick label style={font=\tiny}, label style={font=\scriptsize}, title style={font=\scriptsize},
  ymajorgrids, grid style={gray!20}, axis lines*=left]''']
for ei,(e,elab) in enumerate(ests):
    for gi,(g,glab) in enumerate(gens):
        opts=[]
        if ei==0: opts.append('title={%s}'%glab)
        if gi==0: opts.append('ylabel={%s: $\\bar H - H$}'%elab)
        if ei==len(ests)-1: opts.append('xlabel={Block size $m$}')
        out.append('\\nextgroupplot[%s]'%(','.join(opts)))
        out.append('\\addplot[black!60,densely dashed,forget plot] coordinates {(-0.3,0) (6.3,0)};')
        for h in Hs:
            r=sorted([x for x in rows if x['generator']==g and x['estimator']==e and x['h']==h and x['ok']!='0'],key=lambda x:int(x['m']))
            if not r: continue
            import math
            hv=float(h); shade=int(15+80*(hv-0.1)/0.8)
            coords=' '.join('(%g,%.4f)'%(math.log2(int(x['m'])),float(x['bias'])) for x in r)
            out.append('\\addplot[blue!%d!black!%d, mark=*, mark size=0.8pt, line width=0.5pt] coordinates {%s};'%(shade,100,coords) if False else '\\addplot[color=blue!%d, mark=*, mark size=0.7pt, line width=0.5pt] coordinates {%s};'%(shade,coords))
out.append(r'''\end{groupplot}
\end{tikzpicture}
\end{document}''')
open(sys.argv[2],'w').write('\n'.join(out))
