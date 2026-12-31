"""Recompute the two-time plot, minimax errors and all six fitted comparisons.
Run after law_scores.py. Uses the paired bootstrap stream from that file.
"""
import csv

import numpy as np
from scipy.optimize import linprog
from law_scores import SIZES, DEG, T, F, load, resample, POST, SEED, OUT

def draw_axis(z):
    return 50+(z-.77)*1000

def main():
    rng=np.random.default_rng(SEED)
    for name in SIZES:
        data,_=load(name)
        m,k=resample(data,rng)
        if name=='grid9000': k0=k
    assert name=='new9000'
    eff=k0[0,:,None]*m[0,:,:13][:,POST]
    assert (abs(eff-F[POST])<abs(eff-T[POST])).all()
    p=m[:,:,:13][:,:,[5,12]]
    assert T[5]==2 and T[12]==5
    b=(p[:,:,1]/5)/(p[:,:,0]/2)
    b0=F[-1]/5
    lo,hi=np.quantile(b[1:],[.025,.975],axis=0)
    print('18 of 18 frozen means closer to the fiber curve. Two-time results')
    out=[r'\begin{center}',r'\begin{tikzpicture}[x=1pt,y=1pt,font=\small\sffamily,line cap=round]',
         r'\node[navy,font=\small\sffamily\bfseries] at (13,78){Degree};',
         r'\node[navy,font=\small\sffamily\bfseries] at (165,78){Cost ratio $B(5)$};',
         r'\node[navy,font=\small\sffamily\bfseries] at (350,78){Estimate [95\% interval]};']
    for y in (15,38,61):
        out.append(r'\draw[black!12] (50,%d)--(280,%d);'%(y,y))
    for z,col,label,anchor in [(b0,'teal',r'Fiber law  0.78146','west'),(1.,'navy',r'Linear  1.00000','east')]:
        x=draw_axis(z)
        out.append(r'\draw[%s,thick,dashed] (%.4f,5)--(%.4f,69);'%(col,x,x))
        out.append(r'\node[%s,anchor=%s] at (%.4f,-4){%s};'%(col,anchor,x+(-3 if z==b0 else 3),label))
    dest=OUT/'two_point.csv'
    with dest.open('w',newline='') as stream:
        wr=csv.writer(stream)
        wr.writerow('target W2 W5 B5 p025 p975 B_f k_f minimax_f_pct k_T minimax_T_pct'.split())
        for j,deg in enumerate(DEG):
            vals=[]
            for target,c in [(F,b0),(T,1.)]:
                a=p[0,j]/target[[5,12]]
                minimax=abs(b[0,j]-c)/(b[0,j]+c)
                factor=2/sum(a)
                # Independent epigraph LP in (k, worst error).
                opt=linprog([0,1],A_ub=[[ai,-1] for ai in [*a,*(-a)]],b_ub=[1,1,-1,-1])
                assert opt.success
                np.testing.assert_allclose(opt.x,[factor,minimax],atol=1.e-12,rtol=0.)
                vals.extend([factor,100*minimax])
            row=[deg,*p[0,j],b[0,j],lo[j],hi[j],b0,*vals]
            wr.writerow(row)
            print(deg,' '.join(f'{val:.7f}' for val in row[1:]))
            y=61-23*j
            xl,xh,x=map(draw_axis,(lo[j],hi[j],b[0,j]))
            out.extend([r'\node at (13,%d){%d};'%(y,deg),
                        r'\draw[rust,line width=1.45pt] (%.4f,%d)--(%.4f,%d);'%(xl,y,xh,y),
                        r'\draw[rust] (%.4f,%d)--++(0,6) (%.4f,%d)--++(0,6);'%(xl,y-3,xh,y-3),
                        r'\fill[rust] (%.4f,%d) circle[radius=2.5pt];'%(x,y),
                        r'\node at (350,%d){%.4f \ [%.4f, %.4f]};'%(y,b[0,j],lo[j],hi[j])])
    # Joint, paired differences between adjacent retention settings.
    with (OUT/'paired_ratios.csv').open('w',newline='') as stream:
        wr=csv.writer(stream)
        wr.writerow('first_degree second_degree difference p025 p975'.split())
        for j in (0,1):
            vals=b[:,j]-b[:,j+1]
            wr.writerow([DEG[j],DEG[j+1],vals[0],*np.quantile(vals[1:],[.025,.975])])
    out+=[r'\end{tikzpicture}',r'\end{center}']
    (OUT/'ratio.tex').write_text('\n'.join(out)+'\n')
if __name__=='__main__': main()
