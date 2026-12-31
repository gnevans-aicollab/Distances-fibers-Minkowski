"""Paired spatial-window test for Paper I v0.3. Run inside this directory.
All costs are re-evaluated in null coordinates. No old edge is resampled.
If a check fails do not use the results. See README.md for the protocol.
"""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse, csv, time, math
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
from replicate import pairs, ref
ROOT=Path(__file__).resolve().parent
DESIGN = {'grid9000':(9000,94),'grid18000':(18000,96),'grid36000':(36000,92),
          'grid72000':(72000,70),'new9000':(9000,32)}
LEVELS=(3,5,8)
K=41
TOL=1e-10

def baseline(name):
    n,nd=DESIGN[name]
    with open(ROOT/'data'/(name+'.csv')) as f: db=list(csv.DictReader(f))
    assert len(db)==nd*75
    for r,(g,j,(t,b)) in zip(db,((g,j,p) for g in range(nd) for j in LEVELS for p in pairs)):
        assert (int(r['nodes']),int(r['trial']),int(r['target']),float(r['tau']),float(r['boost']))==(n,g,j,t,b)
        assert int(r['reachable']) and abs(float(r['theory'])-ref[t])<TOL
    arr=np.array([[float(r[c]) for c in ['radius','degree','weighted','hops']] for r in db]).reshape(nd,3,25,4)
    assert (arr[:,:,:,0]==arr[0,0,0,0]).all()
    return arr

def costs(t,x,z,i,j):
    dz=z[j]-z[i]; s=z[i]+z[j]; dt=t[j]-t[i]; dx=x[j]-x[i]
    f=np.divide(np.sinh(dz),dz,out=np.ones_like(dz),where=dz!=0)
    return dz**2+.5*f*(np.exp(-s)*(dt+dx)**2+np.exp(s)*(dt-dx)**2)

def separate_edges(t,x,z,R,n):
    # Match the tie order of checks/replicate.py in v0.2. Only used for new9000.
    k=K; chunks=[]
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
        d2=costs(t,x,z,i,j)
        good=d2<=R**2
        chunks.append((i[good],j[good],d2[good]))
    i,j,d2=[np.concatenate(parts) for parts in zip(*chunks)]
    order=np.argsort(i,kind='stable')
    return i[order],j[order],d2[order]

def enumerate_edges(t,x,z,R,sink0,oldend):
    # Split by endpoint rapidity bins. In the frame of their mean bin center,
    # the exact midpoint rapidity differs from zero by <= half a bin width.
    # The average quadratic form is sinh(dz)/dz times the midpoint form.
    # Thus scaled Euclidean distance here is a lower bound for edge cost.
    # Visit unordered vertex pairs once, then orient by time.
    bins=12; width=3.6/bins
    labels=np.clip(np.floor((z+1.8)/width).astype(int),0,bins-1)
    ids=[np.flatnonzero(labels==h) for h in range(bins)]
    chunks=[]
    for h,aa in enumerate(ids):
        for j in range(h,bins):
            if (j-h-1)*width>R+1.e-12: break
            bb=ids[j]
            a=-1.8+width*(h+j+1)/2
            ch,sh,m=math.cosh(a),math.sinh(a),math.exp(-width/2)
            def cloud(d):
                return np.c_[m*(ch*t[d]-sh*x[d]),m*(ch*x[d]-sh*t[d]),z[d]]
            tree=cKDTree(cloud(aa))
            if h==j:
                ij=tree.query_pairs(R+1e-12,output_type='ndarray')
                u,v=aa[ij[:,0]],aa[ij[:,1]]
            else:
                coo=tree.sparse_distance_matrix(cKDTree(cloud(bb)),R+1e-12,output_type='coo_matrix')
                u,v=aa[coo.row],bb[coo.col]
            keep=np.abs(t[u]-t[v])>np.abs(x[u]-x[v])
            u,v=u[keep],v[keep]
            pos=t[v]>t[u]
            p,q=np.where(pos,u,v),np.where(pos,v,u)
            ok=(p<sink0)|(p>=oldend)
            p,q=p[ok],q[ok]
            d2=costs(t,x,z,p,q)
            ok=d2<=R**2
            chunks.append((p[ok],q[ok],d2[ok]))
    return [np.concatenate(parts) for parts in zip(*chunks)]

def ordered_edges(i,j,d2,keep):
    p,q,c=i[keep],j[keep],d2[keep]
    ix=np.lexsort((q,p))
    return p[ix],q[ix],c[ix]

def run(job):
    name,g,old=job
    n=DESIGN[name][0]; new=(name=='new9000'); R=float(old[0,0,0])
    rng=np.random.default_rng([20261228,n,g] if new else [16381+n,g])
    sink=n+K; end=sink+len(pairs)*K
    inn=slice(K,n+K) if new else slice(0,n)
    source=np.arange(0,K,dtype=np.int32) if new else np.arange(n,n+K,dtype=np.int32)
    t,x=np.zeros(end),np.zeros(end)
    t[inn]=np.sort(rng.uniform(0.,5.,n)); x[inn]=rng.uniform(-2.6,2.6,n)
    z=rng.uniform(-1.8,1.8,end)
    ch,sh=(math.cosh,math.sinh) if new else (np.cosh,np.sinh)
    t[sink:]=np.repeat([T*ch(B) for T,B in pairs],K)
    x[sink:]=np.repeat([T*sh(B) for T,B in pairs],K)
    r2=np.random.default_rng([20261228,3517,int(new),n,g])
    extra=n//8
    t=np.r_[t,r2.uniform(0,5,extra)]
    x=np.r_[x,r2.uniform(2.6,3.25,extra)]
    z=np.r_[z,r2.uniform(-1.8,1.8,extra)]
    i,j,d2=enumerate_edges(t,x,z,R,sink,end)
    orig=(i<end)&(j<end)
    p,q,c=ordered_edges(i,j,d2,orig)
    if new:
        u,v,w=separate_edges(t[:end],x[:end],z[:end],R,n)
        ix=np.lexsort((v,u))
        assert np.array_equal(u[ix],p) and np.array_equal(v[ix],q)
        assert np.max(abs(w[ix]-c))<1.e-12
        p,q,c=u,v,w
    a,b,d=ordered_edges(i,j,d2,~orig)
    del i,j,d2,orig
    nbase=len(c)
    i,j=np.r_[p,a],np.r_[q,b]
    length=np.sqrt(np.r_[c,d])
    cut=np.r_[rng.random(nbase)*np.exp(c/R**2),r2.random(len(d))*np.exp(d/R**2)]
    size=len(z); out=[]
    for l,level in enumerate(LEVELS):
        ix=cut<level/8
        pre=ix[:nbase]
        deg=np.count_nonzero(pre&(p>=inn.start)&(p<inn.stop)&(q>=inn.start)&(q<inn.stop))/n
        assert max(abs(old[l,:,1]-deg))<1e-12, (name,g,level,deg,old[l,0,1])
        # Verify the unexpanded graph against all recorded answers, then
        # recompute on the exact same edges plus the enlarged strip.
        def scores(mask):
            s=i[:len(mask)][mask]; e=j[:len(mask)][mask]
            G=csr_matrix((length[:len(mask)][mask],(s,e)),shape=(size,size))
            assert G.nnz==len(s)
            return np.column_stack([dijkstra(G,directed=True,unweighted=h,indices=source,
                      min_only=True)[sink:end].reshape(-1,K).min(axis=1) for h in (False,True)])
        vals=scores(pre)
        diff=abs(vals-old[l,:,2:])
        assert diff.max()<TOL,(name,g,level,diff.max())
        larger=scores(ix)
        assert (larger<=vals+TOL).all()
        for k,(T,B) in enumerate(pairs):
            assert ref[T]-TOL<=larger[k,0]<=R*larger[k,1]+TOL
            if .5*T*math.exp(B)<=2.6:
                assert max(abs(larger[k]-vals[k]))<TOL
            out.append([name,g,level,T,B,ref[T],vals[k,0],larger[k,0],int(vals[k,1]),int(larger[k,1]),diff[k,0]])
    return out

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--jobs',type=int,default=3)
    parser.add_argument('--limit',type=int,help='Smoke test only. Does not write results.')
    parser.add_argument('--samples',nargs='+',default=list(DESIGN),choices=list(DESIGN))
    args=parser.parse_args()
    start=time.monotonic()
    (ROOT/'results').mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for name in args.samples:
            old=baseline(name)
            jobs=[(name,g,r) for g,r in enumerate(old[:args.limit])]
            out=[]
            for num,rows in enumerate(pool.map(run,jobs),1):
                out.extend(rows)
                if num%20==0:print(name,num,'draws',round(time.monotonic()-start,1),'s',flush=True)
            print(name,len(out),'queries. Max old W discrepancy',max(r[-1] for r in out),
                  'improvements',sum(r[6]-r[7]>TOL for r in out),'elapsed',round(time.monotonic()-start,1),flush=True)
            if args.limit is None:
                with open(ROOT/'results'/(name+'_paired.csv'),'w',newline='') as f:
                    w=csv.writer(f)
                    w.writerow('sample,trial,degree,T,beta,f,W_original,W_wide,H_original,H_wide,abs_replay_delta_W'.split(','))
                    w.writerows(out)
if __name__=='__main__':
    main()
