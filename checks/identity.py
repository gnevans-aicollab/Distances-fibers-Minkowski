"""Numerical checks for (3), the onset expansion and the Appendix A table.

Hyperbolic piecewise geodesics are sampled with Gaussian quadrature on
each segment. This exercises non-collinear changes of direction and stops.
A separate exact-form family tests equality, including the two causal signs.
Numerical checks do not prove the global minimum or its classification.
"""
from math import pi, sqrt
import csv
import numpy as np
from scipy.optimize import brentq
from verify import response

def dot(x,y):
    return x[...,0]*y[...,0]-(x[...,1:]*y[...,1:]).sum(axis=-1)

def check(u, q, w, q0, velocity, weights, J, timelike, vertical=.85):
    def integral(a):
        return weights @ a
    def Q(v):
        return 2*dot(u,v)**2-dot(v,v)
    C=integral(np.cosh(2*(q-q0)))
    assert abs(integral(np.sinh(2*(q-q0))))<1e-11
    np.testing.assert_allclose(dot(u,u),1.,atol=1e-12,rtol=0)
    X=integral(velocity)
    s=sqrt(abs(dot(X,X)))
    assert (dot(X,X)>0)==timelike
    e=w if timelike else (dot(w,X)*w-X)/np.hypot(s,dot(w,X))
    p=s/C
    R=2*dot(u,e)[:,None]*u-e
    total=integral(Q(velocity))+vertical**2*J
    gap=total-(s*s/C+vertical**2*J)
    terms=np.array([integral(Q(velocity-p*R)),2*p*(dot(e,X)-s),p*p*(C-integral(Q(e)))])
    assert min(terms)>-1.e-11
    assert (np.cosh(2*(q-q0))-Q(e)).min()>-1.e-11
    rel=abs(gap-terms.sum())/max(1,total)
    assert rel<1.e-11
    return rel,terms

def exercise():
    rng=np.random.default_rng(20261228)
    nodes,weights=np.polynomial.legendre.leggauss(24)
    t=(nodes+1)*.5
    weights=weights*.5
    errors=[]
    for n in [1,2,3,5]:
        for trial in range(20):
            v=rng.normal(size=(5,n))*.18
            if trial%4==0: v[2]=v[1]
            if trial==0: v[:]=v[0]
            U=np.c_[np.sqrt(1.+(v*v).sum(axis=1)),v]
            h=np.where(np.all(U[:-1]==U[1:],axis=1),0,
                       np.arccosh(np.maximum(1,dot(U[:-1],U[1:]))))
            def at(j,r):
                if h[j]==0: return np.broadcast_to(U[j],np.shape(r)+(n+1,))
                return (np.sinh((1-r)*h[j])[...,None]*U[j]+np.sinh(r*h[j])[...,None]*U[j+1])/np.sinh(h[j])
            wts=np.tile(weights/4,4)
            u=np.vstack([at(i,t) for i in range(4)])
            q=np.concatenate([h[:i].sum()+t*h[i] for i in range(4)])
            q0=np.log((wts@np.exp(2*q))/(wts@np.exp(-2*q)))/4
            j=min(np.searchsorted(np.cumsum(h),q0),3)
            w=at(j, (q0-h[:j].sum())/h[j] if h[j] else 0.)
            # Piecewise constant projected tangent, with prescribed mean.
            noise=rng.normal(size=(4,n+1))*.2
            noise-=noise.mean(axis=0)
            for timelike in [True,False]:
                vel=np.repeat(noise,len(t),axis=0)
                vel[:,0 if timelike else 1]+=1.7
                err,_=check(u,q,w,q0,vel,wts,4*(h@h),timelike)
                errors.append(err)
        # Signed rapidity linear through w at t = 1/2.
        q=1.6*t
        a=q-.8
        u=np.zeros((len(t),n+1))
        u[:,0]=np.cosh(a)
        u[:,1]=np.sinh(a)
        w=np.eye(n+1)[0]
        for timelike in [True,False]:
            vel=np.zeros_like(u)
            vel[:,0 if timelike else 1]=np.cosh(2*a)
            vel[:,1 if timelike else 0]=np.sinh(2*a)
            err,terms=check(u,q,w,.8,vel,weights,1.6**2,timelike)
            assert max(abs(terms))<1e-12
            errors.append(err)
    print(len(errors),'histories. Maximum scaled residual in (3)',max(errors))

def response_table():
    sc=pi/sqrt(2)
    with open('inverse.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['s','a','D','ds_dD'])
        for s in [sc,2.5,5.,10.,100.]:
            a=0. if s==sc else brentq(lambda a:response(a)[0]-s,0,5,xtol=1.e-14)
            D=response(a)[1]
            assert abs(brentq(lambda b:response(b)[1]-D,0,5,xtol=1e-14)-a)<1.e-12
            row=[s,a,D,sqrt(np.cosh(2*a))]
            print('{:.9f} {:.6f} {:.6f} {:.4f}'.format(*row))
            out.writerow(row)
    for a in [.04,.02,.01]:
        s,D=response(a)
        delta=s/sc-1.
        coeff=(s-D)/(sc*delta**2)
        assert abs(coeff-2/3)<2*delta
        print('a =',a,'onset coefficient',coeff)

if __name__=='__main__':
    exercise()
    response_table()
