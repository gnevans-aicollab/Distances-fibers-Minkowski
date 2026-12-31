"""Three controls for the cost of changing the measuring frame. Run with assertions enabled."""
from window import baseline, enumerate_edges, separate_edges, ordered_edges, LEVELS, K, pairs, ref, ROOT
from concurrent.futures import ProcessPoolExecutor
import math, csv
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss

N=9000
T=np.array(list(ref.keys()))[:13]
assert T.tolist()==[p[0] for p in pairs[:13]]
F=np.array([ref[t] for t in T])
OUT=ROOT/'results'
OUT.mkdir(exist_ok=True)
def expected(R):
    # Quadrature on a ball sector, polar angle measured from +eta.
    # Reflect across x=0 and eta=0. The polar measure is sin(theta).
    u,w=leggauss(24)
    r,a,b=np.ix_((u+1)*R/2,(u+1)*np.pi/4,(u+1)*np.pi/8)
    dt=r*np.sin(a)*np.cos(b)
    dx=r*np.sin(a)*np.sin(b)
    dz=r*np.cos(a)
    p=(1-dt/5)*(1-dx/5.2)*(1-dz/3.6)
    weight=np.einsum('i,j,k->ijk',w,w,w)*4*R/2*np.pi/4*np.pi/8
    return (N-1)/(5*5.2*3.6)*np.sum(weight*p*r*r*np.sin(a)*np.exp(-(r/R)**2))
R0=brentq(lambda r:expected(r)-8,.2,.9)
def run(job):
    new,j,R,target=job
    rng=np.random.default_rng([20261228,N,j] if new else [16381+N,j])
    sink=N+K
    end=sink+len(pairs)*K
    start=K if new else 0
    interior=slice(start,start+N)
    src=np.arange(0 if new else N,K if new else sink,dtype=np.int32)
    t=np.zeros(end); x=t.copy()
    t[interior]=np.sort(rng.uniform(0,5,N))
    x[interior]=rng.uniform(-2.6,2.6,N)
    z=rng.uniform(-1.8,1.8,end)
    ch,sh=(math.cosh,math.sinh) if new else (np.cosh,np.sinh)
    t[sink:]=np.repeat([s*ch(b) for s,b in pairs],K)
    x[sink:]=np.repeat([s*sh(b) for s,b in pairs],K)
    if new:
        p,q,c=separate_edges(t,x,z,R,N)
    else:
        i,h,c=enumerate_edges(t,x,z,R,sink,end)
        p,q,c=ordered_edges(i,h,c,np.ones(len(i),bool))
    marks=rng.random(len(p))*np.exp(c/R**2)
    def weight(i,h):
        return np.sqrt((t[i]-t[h])**2+(x[i]-x[h])**2+(z[i]-z[h])**2)
    def measure(i,h,cut,d):
        # Check all candidates, including those that may be dropped at retention.
        assert (i<sink).all(), "a target probe has outgoing edges"
        assert ((h<src[0]) | (h>src[-1])).all(), "an edge enters a source probe"
        assert (t[h]-t[i]>np.abs(x[h]-x[i])).all()
        rows=[]
        for degree in LEVELS:
            use=cut<degree/8
            e,v=i[use],h[use]
            g=csr_matrix((d[use],(e,v)),shape=(end,end))
            deg=np.count_nonzero((e>=start)&(v>=start)&(e<start+N)&(v<start+N))/N
            val=dijkstra(g,directed=True,indices=src,min_only=True)[sink:].reshape(-1,K)[:13].min(axis=1)
            rows.append(np.r_[deg,val])
        return np.array(rows)
    original=measure(p,q,marks,np.sqrt(c))
    reweighted=measure(p,q,marks,weight(p,q))
    # Rebuild all edges using the product metric and independent edge marks.
    i,h=cKDTree(np.c_[t,x,z]).query_pairs(R0,output_type='ndarray').T
    ok=(abs(t[i]-t[h])>abs(x[i]-x[h])) & (np.minimum(i,h)<sink)
    i,h=i[ok],h[ok]
    i,h=np.where(t[i]<t[h],i,h),np.where(t[i]<t[h],h,i)
    ix=np.lexsort((h,i)); i,h=i[ix],h[ix]
    d=weight(i,h)
    mark=np.random.default_rng([20261228,371,int(new),j]).random(len(i))*np.exp((d/R0)**2)
    # Time orientation can put an earlier target at the tail of an edge.
    # Mask after assigning marks to preserve each valid edge's random draw.
    valid=i<sink
    product=measure(i[valid],h[valid],mark[valid],d[valid])
    # Sonnet protocol, source-first indexing. Preserve training rapidities
    # by permuting the interior-first arrays with the vertices.
    idx=np.r_[src,np.arange(start,start+N),np.arange(sink,sink+13*K)]
    y=np.c_[t[idx],x[idx],z[idx]]
    u,v=cKDTree(y).query_pairs(R,output_type="ndarray").T
    flip=y[u,0]>y[v,0]
    i,h=np.where(flip,v,u),np.where(flip,u,v)
    good=(y[h,0]-y[i,0]>abs(y[h,1]-y[i,1]))&(i<sink)&(h>=K)
    i,h=i[good],h[good]
    order=np.lexsort((h,i)); i,h=i[order],h[order]
    dist2=((y[i]-y[h])**2).sum(axis=1)
    prob=np.exp(-dist2/R**2)
    assert (i<sink).all() and (h>=K).all()
    inn=(i>=K)&(h<sink)
    full=prob[inn].sum()/N
    assert full>=max(target)
    edge_rng=np.random.default_rng([20261228,991 if new else 992,j])
    uniforms=edge_rng.random(len(i))
    rows=[]
    for level in target:
        use=uniforms<prob*(level/full)
        g=csr_matrix((np.sqrt(dist2[use]),(i[use],h[use])),shape=(len(y),len(y)))
        costs=dijkstra(g,directed=True,indices=np.arange(K),min_only=True)[sink:].reshape(13,K).min(axis=1)
        rows.append(np.r_[np.sum(inn & use)/N,costs])
    if new:
        from frozen_control import frozen
        ww,dd=frozen(j,target)
        np.testing.assert_allclose(rows,np.c_[dd,ww],atol=1e-12,rtol=0)
    return np.stack([original,rows,reweighted,product])

def main():
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("--jobs",type=int,default=2)
    args=parser.parse_args()
    print('product radius',R0,'expected degree',expected(R0))
    with ProcessPoolExecutor(args.jobs) as pool:
        for new,name in enumerate(['grid9000','new9000']):
            old=baseline(name)
            results=np.array(list(pool.map(run,[(new,j,old[0,0,0,0],old[:,:,0,1].mean(axis=0)) for j in range(len(old))])))
            np.testing.assert_allclose(results[:,0,:,0],old[:,:,0,1],rtol=0,atol=1e-12)
            err=abs(results[:,0,:,1:]-old[:,:,:13,2]).max()
            print(name,'replay max error',err,'degrees',results[:,:,:,0].mean(axis=0),'unreachable',np.isinf(results[:,:,:,1:]).sum(axis=(0,3)))
            assert np.isfinite(results).all()
            assert err<1e-10 and (results[:,1:,:,1:]>=T-1e-10).all()
            assert np.array_equal(results[:,0,:,0],results[:,2,:,0])
            np.save(OUT/(name+'.npy'),results)
if __name__=='__main__':main()
