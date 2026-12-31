"""Reproduce the paper-v0.3 comparison using five frozen datasets. Python >=3.10.
Uses a paired nonparametric bootstrap over entire draws. See README.md.
"""
import csv
import math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.special import ellipk, ellipe

BASE = Path(__file__).resolve().parent
OUT = BASE / "results"
OUT.mkdir(exist_ok=True)
B, SEED = 10000, 20261228
SIZES = {"grid9000":94, "grid18000":96, "grid36000":92, "grid72000":70, "new9000":32}
DEG = [3,5,8]
TC = np.pi / np.sqrt(2)
T = np.array([.75,1,1.25,1.5,1.75,2,TC,2.5,3,3.5,4,4.5,5])
TRAIN = np.isin(T,[1.,1.5,2.])
TEST = ~TRAIN
POST = T > TC
MATCH = np.flatnonzero(TEST & (T < 5))
def f(t):
    # Eq. (7) at lambda=1. SciPy takes parameter, not modulus.
    if t<=TC: return t
    def residual(b):
        return np.sqrt(2)*(2*ellipe(-b*b)-ellipk(-b*b))-t
    b = brentq(residual,0,t,xtol=2e-14)
    return np.sqrt(2+4*b*b)*ellipk(-b*b)
F = np.array([f(t) for t in T])
ALL = list(zip(T, np.zeros(len(T)))) + list(zip(T[:-1], np.full(12,.35)))
def load(sample):
    n = SIZES[sample]
    with (BASE / 'data' / (sample+'.csv')).open() as stream:
        rows=list(csv.DictReader(stream))
    assert len(rows)==n*3*25
    weights=np.full((n,3,25),np.nan)
    degree=np.full((n,3),np.nan)
    for row in rows:
        i=int(row['trial'])
        j=DEG.index(int(row['target']))
        a=ALL.index((float(row['tau']),float(row['boost'])))
        assert 0<=i<n and np.isnan(weights[i,j,a])
        assert int(row['reachable']) == 1
        assert int(row['nodes']) == int(sample[4:] if sample.startswith('grid') else sample[3:])
        y=float(row['weighted'])
        exact=F[a if a<13 else a-13]
        assert abs(exact-float(row['theory']))<1.e-10
        assert exact-1.e-10<=y<=int(row['hops'])*float(row['radius'])+1.e-10
        weights[i,j,a]=y
        assert np.isnan(degree[i,j]) or degree[i,j]==float(row['degree'])
        degree[i,j]=float(row['degree'])
    assert np.isfinite(weights).all() and np.isfinite(degree).all()
    assert np.max(np.diff(weights,axis=1))<=1.e-10
    return weights,degree

def resample(y,rng):
    # Row zero retains the original observations. Each later row is one paired resample.
    n=len(y)
    counts=np.vstack((np.ones(n),rng.multinomial(n,np.ones(n)/n,size=B)))
    def means(values):
        return (counts @ values.reshape(n,-1) / n).reshape((B+1,)+values.shape[1:])
    m=means(y)
    cal=y[:,:,:13][:,:,TRAIN]
    k=means((cal*T[TRAIN]).sum(axis=-1))/means((cal**2).sum(axis=-1))
    return m,k

def scores(m,k):
    w=m[:,:,:13]*k[:,:,None]
    b=m[:,:,13:]*k[:,:,None]
    out={"k":k}
    for label,idx in [('test',TEST),('post',POST)]:
        ef=np.abs(w-F)[:,:,idx]
        et=np.abs(w-T)[:,:,idx]
        s=100*np.mean(ef/F[idx],axis=-1)
        common=100*np.mean(ef/T[idx],axis=-1)
        t=100*np.mean(et/T[idx],axis=-1)
        out.update({label+'_Mf':s,label+'_MT':t,label+'_gap':t-s,
                    label+'_Mf_common':common,label+'_gap_common':t-common})
    # Nine common untrained times, excluding T=5 (no boosted query).
    def matched(v,ref): return 100*np.abs(v[:,:,MATCH]/ref[MATCH]-1).mean(axis=-1)
    out['matched_rest_Mf']=matched(w,F)
    out['matched_boost_Mf']=matched(b,F)
    out['matched_boost_MT']=matched(b,T)
    bias=100*(b[:,:,MATCH]-w[:,:,MATCH])/F[MATCH]
    out['paired_shift']=bias.mean(axis=-1)
    out['paired_abs_shift']=np.abs(bias).mean(axis=-1)
    out['paired_last_shift']=bias[:,:,-1]
    out['mean_W5']=w[:,:,12]
    out['mean_W2']=w[:,:,5]
    out['shape_ratio']=(w[:,:,12]/5)/(w[:,:,5]/2)
    return out

def intervals(a):
    lo,hi=np.quantile(a[1:], [.025,.975],axis=0)
    return np.stack([a[0],lo,hi],axis=-1)

def main():
    rng=np.random.default_rng(SEED)
    overview=[]; detail=[]; pointwise=[]; totals=0; maxw=0
    for s,n in SIZES.items():
        y,d=load(s)
        m,k=resample(y,rng)
        totals+=int((y[:,:,12]<5).sum())
        maxw=max(maxw,float(y[:,:,12].max()))
        if s=='grid9000': archived=k.copy()
        fits=[('raw',np.ones_like(k)),('fit',k)]
        if s=='new9000':
            fits.extend([('frozen',np.broadcast_to(archived[:1],k.shape)),('transfer_joint',archived)])
        for label,scale in fits:
            out=scores(m,scale)
            if label=='raw': shape=out['shape_ratio'].copy()
            else: np.testing.assert_allclose(out['shape_ratio'],shape,rtol=1.e-13,atol=1.e-13)
            for j,degree in enumerate(DEG):
                ident=[s,n,degree,label]
                overview.append(ident+[d[:,j].mean(),int((y[:,j,12]<5).sum()),y[:,j,12].max()]
                                +[val[0,j] for val in out.values()])
            for field,val in out.items():
                for j,triplet in enumerate(intervals(val)):
                    detail.append([s,n,DEG[j],label,field,*triplet])
            if label!='transfer_joint':
                for a,(t,beta) in enumerate(ALL):
                    th=F[a if a<13 else a-13]
                    means=m[:,:,a]*scale
                    for j,triplet in enumerate(intervals(means)):
                        pointwise.append([s,DEG[j],label,t,beta,th,*triplet,100*(triplet[0]/th-1),100*(triplet[0]/t-1)])
        print(s, n,'draws verified. Max raw W at T=5', y[:,:,12].max())
    assert totals==3*sum(SIZES.values())
    print('Raw W<5 at T=5',totals,'of',3*sum(SIZES.values()), 'overall maximum',maxw)
    print('Continuum ratio',F[-1]/5)
    def save(name,fields,rows):
        with (OUT/(name+'.csv')).open('w',newline='') as stream:
            w=csv.writer(stream)
            w.writerow(fields.split()); w.writerows(rows)
    save('comparison','sample draws degree scale actual_degree raw_below_5 raw_max_at_5 '+' '.join(out),overview)
    save('intervals','sample draws degree scale statistic estimate p025 p975',detail)
    save('by_time','sample degree scale T boost f mean p025 p975 signed_pct_f signed_pct_T',pointwise)

if __name__=='__main__': main()
