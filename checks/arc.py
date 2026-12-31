"""Coordinates of the dimensionless plots in Appendix A.
Writes arc.csv (right panel) and response.csv (left panel).
"""
from pathlib import Path
from math import sqrt,sin,cos,asinh,pi,tanh
from scipy.optimize import brentq
from scipy.integrate import quad
import numpy as np
from verify import response

def curves():
    a=brentq(lambda a:response(a)[0]-5,0,3,xtol=1e-14)
    b=np.sinh(a)
    def horizontal_t(q):
        h2=(b*sin(q))**2
        return (1+2*h2)/sqrt(2+2*h2)
    def point(q):
        t=quad(horizontal_t,q,pi/2,epsabs=2e-13,epsrel=2e-13)[0]
        eta=asinh(b*sin(q))
        x=sqrt(2)*b*cos(q)
        return t,x,eta,tanh(2*eta)
    arc=np.array([point(q) for q in np.linspace(pi/2,-pi/2,161)])
    t,x,z,v=arc.T
    assert max(abs(t+t[::-1]-5))<1.e-12
    assert max(abs(x-x[::-1]))<1.e-12 and max(abs(v))<1
    assert np.all(np.diff(t)>abs(np.diff(x)))
    assert abs(t[-1]-5)<1.e-12 and abs(x[0])+abs(x[-1])<1.e-12
    top=brentq(lambda a: response(a)[0]-10.,0,3,xtol=1e-14)
    resp=np.array([[0.,0.]]+[response(a) for a in np.linspace(0,top,81)])
    assert np.all(np.diff(resp,axis=0)>0)
    print('T=5, lambda=1.  a, x_max, D, peak |dx/dt|:',a,x.max(),response(a)[1],max(abs(v)))
    return arc,resp

if __name__=='__main__':
    arc,resp=curves()
    np.savetxt('arc.csv',arc,delimiter=',',header='t,x,eta,dx_dt',comments='')
    np.savetxt('response.csv',resp,delimiter=',',header='s,D',comments='')
