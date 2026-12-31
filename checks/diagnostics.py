"""Second analysis of the archived comparisons. Run from the checks directory.
Rebuilds diagnostics.csv and the TeX rows for Appendix B. Uses paired queries.
"""
import csv
from pathlib import Path

import numpy as np

from replicate import pairs, ref, times

test = ~np.isin(times, [1.0, 1.5, 2.0])
train = ~test
f = np.array([ref[t] for t in times])
samples = [('grid9000',94), ('grid18000',96), ('grid36000',92),
           ('grid72000',70), ('new9000',32)]
targets = [3, 5, 8]

def load(sample, count):
    with (Path('data') / (sample+'.csv')).open() as file:
        rows = list(csv.DictReader(file))
    # Validate the full set, including the built-in boosted queries. All
    # queries must be reachable in these frozen samples. Never silently omit.
    assert len(rows) == count * len(targets) * len(pairs)
    expected = [(i,j,t,b) for i in range(count) for j in targets for t,b in pairs]
    assert [(int(d['trial']), int(d['target']), float(d['tau']), float(d['boost']))
            for d in rows] == expected
    assert all(int(d['reachable']) == 1 for d in rows)
    cols = ['hops', 'weighted']
    values = np.array([[float(d[c]) for c in cols] for d in rows])
    assert np.isfinite(values).all() and np.all(values>0)
    return values.reshape(count,3,25,2)

def fit(z):
    cal = z[:,:,:13,:][:,:,train,:]
    return (cal*np.asarray(times)[None,None,train,None]).sum(axis=(0,2))/(cal**2).sum(axis=(0,2))

def score(z, k):
    err = 100*(z[:,:,:13,:]*k[None,:,None,:]/f[None,None,:,None]-1)
    err = err[:,:,test,:]
    means = np.abs(err.mean(axis=0)).mean(axis=1)
    indiv = np.abs(err).mean(axis=(0,2))
    assert np.all(means<=indiv+1.e-10)
    return means,indiv

def main():
    with open('summary.csv') as file:
        orig={(r['sample'],int(r['target'])):r for r in csv.DictReader(file)}
    with open('diagnostics.csv','w',newline='') as file:
        w=csv.writer(file)
        w.writerow(['sample','target','calibration','k_H','k_W','mean_H','mean_W','raw_W','individual_H','individual_W'])
        for name,count in samples:
            z=load(name,count)
            k=fit(z)
            if name=='grid9000': frozen=k.copy()
            M,I=score(z,k)
            R,_=score(z,np.ones_like(k))
            for i,d in enumerate(targets):
                old=orig[name,d]
                check=[float(old[field]) for field in ['kH','kW','scaled_H_pct','scaled_W_pct','raw_W_pct']]
                np.testing.assert_allclose([*k[i],*M[i],R[i,1]],check,atol=1e-9,rtol=0)
                w.writerow([name,d,'own',*k[i],*M[i],R[i,1],*I[i]])
                label = (('9,000 (new)' if name=='new9000' else format(int(name[4:]),',')) if i==0 else '')
                print(label,'&',count if i==0 else '','&',d,'&',' & '.join(f'{a:.2f}' for a in [M[i,0],R[i,1],M[i,1],*I[i]]),r'\\')
            if name=='new9000':
                M,I=score(z,frozen)
                for i,d in enumerate(targets):
                    w.writerow([name,d,'grid9000',*frozen[i],*M[i],R[i,1],*I[i]])

if __name__=='__main__':
    main()
