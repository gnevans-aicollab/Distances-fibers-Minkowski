"""Regenerate one original draw at each density, check raw paths and coefficients.
This uses the original generator and seed convention, rebuilding nested graphs explicitly.
"""
import argparse,csv
from pathlib import Path
import numpy as np
from scipy.sparse.csgraph import dijkstra
import minkowski_lattice as m
from replicate import ref

def audit(n,nominal):
    cfg=argparse.Namespace(dim=1,nodes=n,radius=.43*(18000/n*8/nominal)**(1/3),lam=1.,eta_max=1.8,half_width=2.6,probes=41,boost=.35,kernel='disk',seed=16381+n)
    rng=np.random.default_rng([cfg.seed,0])
    X,U,V,pairs=m.sprinkle(cfg,rng)
    G=m.graph(cfg,rng,X,U,V,float('inf'))
    u=rng.random(G.nnz)
    with Path(f'data/grid{n}.csv').open() as f:
        db={(int(r['target']),float(r['tau']),float(r['boost'])):r for r in csv.DictReader(f) if int(r['trial'])==0}
    assert len(db)==75
    # Check sampled edges via an analytic null-coordinate expression.
    ix=np.random.default_rng(127).choice(G.nnz,size=2000,replace=False)
    i=np.searchsorted(G.indptr,ix,side='right')-1
    j=G.indices[ix]
    dt,dx=(X[j]-X[i]).T
    assert np.all(dt>abs(dx))
    dz=(V[j]-V[i]).ravel(); z=(V[j]+V[i]).ravel()
    q=.5*np.sinh(dz)/dz*((dt+dx)**2*np.exp(-z)+(dt-dx)**2*np.exp(z))+dz**2
    err=max(abs(q-G.data[ix]**2))
    assert err<2e-11
    for target in [3,5,8]:
        graph=G.copy()
        graph.data[u>=np.exp(-(G.data/cfg.radius)**2)*(target/8)]=0
        graph.eliminate_zeros()
        degree=np.sum(graph.indices[:graph.indptr[n]]<n)/n
        for unweighted in (False,True):
            dist=dijkstra(graph,directed=True,unweighted=unweighted,indices=np.arange(n,n+41,dtype=np.int32),min_only=True)
            for (tau,b),value in zip(pairs,dist[n+41:].reshape(-1,41).min(axis=1)):
                row=db[target,tau,b]
                assert abs(degree-float(row['degree']))<1e-11
                assert abs(value-float(row['hops' if unweighted else 'weighted']))<1e-10
                assert abs(ref[tau]-float(row['theory']))<1e-10
    print(n,'trial 0: 75 archived queries matched. Maximum squared edge-cost discrepancy',err,flush=True)

if __name__=='__main__':
    for n,nominal in [(9000,7.388),(18000,7.715),(36000,7.986),(72000,8.212)]:
        audit(n,nominal)
