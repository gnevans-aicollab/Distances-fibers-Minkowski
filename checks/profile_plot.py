"""Create the self-contained TikZ comparison for Figure 2 from all 13 rest times."""
from pathlib import Path
import csv
from math import sqrt, pi
from scipy.optimize import brentq
from scipy.special import ellipk, ellipe
from law_scores import T, F
import numpy as np
out=Path(__file__).resolve().parent/'results'
with (out/'profiles.csv').open() as f:
    data=list(csv.DictReader(f))
def relative(t):
    if t<=pi/sqrt(2):return 1.
    b=brentq(lambda q:sqrt(2)*(2*ellipe(-q*q)-ellipk(-q*q))-t,0.,4.)
    return sqrt(2+4*b*b)*ellipk(-b*b)/t
for t,f in zip(T,F):assert abs(relative(t)*t-f)<1.e-10
xx=np.r_[.75,np.linspace(pi/sqrt(2),5,90)]
def pts(xs,ys):return ' '.join(f'({t:.6f},{v:.6f})' for t,v in zip(xs,ys))
lines=[r'\begin{center}',r'\begin{tikzpicture}[x=1pt,y=1pt,font=\footnotesize\sffamily,line join=round,line cap=round]']
for d,n in enumerate([3,5,8]):
    lines+=[rf'\begin{{scope}}[shift={{({d*139},0)}}]',
            r'\node[navy,font=\small\sffamily\bfseries] at (61,129) {Degree '+str(n)+'};',
            r'\begin{scope}[x=27pt,y=400pt,shift={(-.65,-.765)}]']
    for tick in [.8,.9,1.]:
        lines.append(r'\draw[black!15] (.66,%.2f)--(5.12,%.2f);'%(tick,tick))
        if not d:lines.append(r'\node[left,navy] at (.66,%.2f) {%.2f};'%(tick,tick))
    lines.extend([r'\draw[navy!45,densely dotted] (2.221441,.765)--(2.221441,1.041);',
                  r'\draw[navy!60,thin] (.66,1.04)--(.66,.765)--(5.12,.765);',
                  r'\draw[navy!70,densely dashed] (.66,1)--(5.12,1);',
                  r'\draw[navy,line width=1.15pt] plot coordinates {'+pts(xx,[relative(t) for t in xx])+'};'])
    for t in range(1,6):lines.append(r'\node[below,navy] at (%d,.763) {%d};'%(t,t))
    for k,color,mark in [(1,'rust','square*'),(2,'violet','triangle*'),(0,'teal','*')]:
        seq=data[39*k+13*d:39*k+13*d+13]
        assert all(float(r['T'])==t and int(r['degree'])==n for r,t in zip(seq,T))
        path=pts(T,[float(r['B']) for r in seq])
        lines.append(r'\draw['+color+r',line width=.85pt] plot[mark='+mark+',mark size='+('1.52' if k!=2 else '2.00')+r'pt,mark options={solid,fill='+color+r'}] coordinates {'+path+'};')
    lines+=[r'\end{scope}',r'\end{scope}']
lines+=[r'''\node[navy] at (200,-23) {Proper time $T$ in units of $\lambda$};
\draw[teal,line width=1pt] (3,-41)--(19,-41);
\fill[teal] (11,-41) circle[radius=1.7pt];
\node[anchor=west] at (20,-41){Fiber graph};
\draw[violet,line width=1pt] (95,-41)--(111,-41);
\fill[violet] (100.5,-43)--(105.5,-43)--(103,-38.5)--cycle;
\node[anchor=west] at (112,-41){Same edges};
\draw[rust,line width=1pt] (185,-41)--(201,-41);
\fill[rust] (191.3,-42.7) rectangle (194.7,-39.3);
\node[anchor=west] at (202,-41){Matched degree};
\draw[navy,line width=1.15pt] (300,-41)--(316,-41);
\node[anchor=west] at (317,-41){Continuum $f_1(T)/T$};
\end{tikzpicture}
\end{center}''']
(out/'profiles.tex').write_text('\n'.join(lines)+'\n')
