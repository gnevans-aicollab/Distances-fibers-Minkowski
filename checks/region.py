"""Numerical checks of Appendix B. These check normalization, not optimality."""
from math import cosh, sinh, log, sqrt, tanh, pi, asinh
from scipy.integrate import quad
from pathlib import Path
import csv
import numpy as np

def main():
    out=Path(__file__).resolve().parent/'results'
    rows=[]
    # At unit speed in the half-plane and zero initial height the circle
    # (X - sinh(A))^2 + Y^2 = cosh(A)^2 reaches X=sinh(A) at its top.
    for lam in (.2,1.0,sqrt(2),3.0):
        for A in (0.03,.5,pi/sqrt(8),2,4):
            P=lam*sinh(A)
            a=P/sqrt(2)
            def point(t):
                y=cosh(A)/cosh(A-t)
                x=cosh(A)*(tanh(A)-tanh(A-t))
                return x,y
            for t in np.linspace(0,A,21):
                x,y=point(t)
                assert abs((x-sinh(A))**2+y*y-cosh(A)**2)<=2.e-11
            def dx(t):return cosh(A)/cosh(A-t)**2
            def speed(t):
                _,y=point(t)
                return lam*sqrt((dx(t)/y)**2+tanh(A-t)**2)
            horizontal=2*lam*quad(dx,0,A,epsabs=1e-13)[0]
            lift=2*quad(speed,0,A,epsabs=1e-13)[0]
            assert abs(horizontal-2*P)<1e-10 and abs(lift-2*lam*asinh(P/lam))<1e-10
            assert abs(horizontal-2*lam*sinh(lift/(2*lam)))<1e-10
            # Translated null legs and fixed endpoint observers on the two
            # spacelike connectors, with endpoint rapidity magnitude log cosh A.
            for rel in (1.,1e-2,1e-4,1e-6):
                delta=rel*a
                length=lift+2*delta*sqrt(cosh(2*log(cosh(A))))
                parallel=horizontal+2*delta
                assert 2*lam*sinh(length/(2*lam))>=parallel-1.e-11
                rows.append((lam,A,a,delta,horizontal,lift,parallel,length))
    with (out/'region.csv').open('w',newline='') as h:
        w=csv.writer(h)
        w.writerow('lambda half_length_in_lambda a delta horizontal_limit varying_limit horizontal_path varying_path'.split())
        w.writerows(rows)
    print('Checked half-plane geodesic costs and slit-domain connectors at',len(rows),'settings.')
if __name__=='__main__':main()
