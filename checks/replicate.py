"""Independent 1+1 implementation. Run in this directory. About 1 min on a CPU.
No imports from the original generator. Computes directed distances in time order.
"""
from pathlib import Path
import csv, math
import numpy as np
from scipy.spatial import cKDTree
from scipy.integrate import quad
from scipy.optimize import brentq

TC=math.pi/math.sqrt(2)
def continuum(t):
    if t<=TC: return t
    def integral(b,power):
        def integrand(u):
            w=b*math.sin(u)
            return (1+2*w*w)**power/math.sqrt(1+w*w)
        return quad(integrand,0,math.pi/2,epsabs=2e-13,epsrel=2e-13)[0]
    b=brentq(lambda b: math.sqrt(2)*integral(b,1)-t,0,t,xtol=2e-14)
    return math.sqrt(2+4*b*b)*integral(b,0)
times=[.75,1.,1.25,1.5,1.75,2.,TC,2.5,3.,3.5,4.,4.5,5.]
pairs=[(t,0.) for t in times]+[(t,.35) for t in times[:-1]]
ref={t:continuum(t) for t in times}

def replicate(trial,n=9000):
    rng=np.random.default_rng([20261228,n,trial])
    R=.43*(18000/n*8/7.388)**(1/3)
    k=41
    # Indices are topological. The first k are sources, the last 25k sinks.
    t=np.r_[np.zeros(k), np.sort(rng.uniform(0,5,n)),np.repeat([T*math.cosh(b) for T,b in pairs],k)]
    x=np.r_[np.zeros(k), rng.uniform(-2.6,2.6,n),np.repeat([T*math.sinh(b) for T,b in pairs],k)]
    z=rng.uniform(-1.8,1.8,len(t))
    # In bins of rapidity, apply a fixed boost to ALL coordinates for each tree.
    # For an origin in the bin every intermediate rapidity differs from the
    # bin center by <= R + half_width. Euclidean length in this frame is
    # at most exp(R+half_width) times instantaneous observer length.
    chunks=[]
    labels=np.clip(np.floor((z[:n+k]+1.8)/.4).astype(int),0,8)
    for h in range(9):
        a=-1.6+.4*h
        ch,sh=math.cosh(a),math.sinh(a)
        m=math.exp(-R-.2)
        cloud=np.c_[m*(ch*t-sh*x),m*(ch*x-sh*t),z]
        src=np.flatnonzero(labels==h)
        near=cKDTree(cloud[src]).sparse_distance_matrix(cKDTree(cloud),R+1e-12,output_type='coo_matrix')
        i,j=src[near.row],near.col
        mask=(i<j)&((t[j]-t[i])>abs(x[j]-x[i]))
        i,j=i[mask],j[mask]
        # Integrate exp(+/-2 eta) in null coordinates exactly, lambda=1.
        dz=z[j]-z[i]; s=z[i]+z[j]; dt=t[j]-t[i]; dx=x[j]-x[i]
        f=np.divide(np.sinh(dz),dz,out=np.ones_like(dz),where=dz!=0)
        cost=dz**2+.5*f*(np.exp(-s)*(dt+dx)**2+np.exp(s)*(dt-dx)**2)
        good=cost<=R**2
        chunks.append((i[good],j[good],cost[good]))
    i,j,cost=[np.concatenate(parts) for parts in zip(*chunks)]
    order=np.argsort(i,kind='stable')
    i,j,cost=i[order],j[order],cost[order]
    cut=rng.random(len(i))*np.exp(cost/R**2)
    for target in (3,5,8):
        take=cut<target/8
        frm,to,w=i[take],j[take],np.sqrt(cost[take])
        assert np.all(to>frm)
        deg=np.count_nonzero((frm>=k)&(to<n+k))/n
        ptr=np.searchsorted(frm,np.arange(n+k+1))
        dist=np.full(len(z),np.inf); hops=dist.copy()
        dist[:k]=hops[:k]=0
        for u in range(n+k):
            l,r=ptr[u],ptr[u+1]
            if l==r or not np.isfinite(dist[u]): continue
            dest=to[l:r]
            dist[dest]=np.minimum(dist[dest],dist[u]+w[l:r])
            hops[dest]=np.minimum(hops[dest],hops[u]+1)
        for idx,(tau,boost) in enumerate(pairs):
            start=n+(1+idx)*k
            d=dist[start:start+k].min(); h=hops[start:start+k].min()
            ok=bool(np.isfinite(d))
            assert ok==bool(np.isfinite(h))
            if ok: assert ref[tau]-1e-10<=d<=R*h+1e-10
            yield [trial,tau,boost,ref[tau],int(ok),int(h) if ok else '',d if ok else '',deg,n,R,target]

if __name__=='__main__':
    with Path('data/new9000.csv').open('w',newline='') as out:
        wr=csv.writer(out)
        wr.writerow('trial tau boost theory reachable hops weighted degree nodes radius target'.split())
        for ii in range(32):
            wr.writerows(replicate(ii));out.flush()
            print(ii+1,flush=True)
