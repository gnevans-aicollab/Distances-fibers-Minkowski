"""Spot-check the extra edges by testing every pair touching the strip.
The direct reference uses the rapidity midpoint in place of null coordinates.
Also compare every legacy appendix score with its reconstruction.
"""
from window import (np,csv,ROOT,LEVELS,DESIGN,K,pairs,baseline,enumerate_edges,
                    ordered_edges,math)
from window_scores import response

def check_edges(name,g):
    n=9000; new=name=='new9000'
    r=baseline(name)[g,0,0,0]
    rng=np.random.default_rng([20261228,n,g] if new else [16381+n,g])
    sink=n+K; end=sink+len(pairs)*K
    inn=slice(K,n+K) if new else slice(0,n)
    t,x=np.zeros(end),np.zeros(end)
    t[inn]=np.sort(rng.uniform(0.,5.,n)); x[inn]=rng.uniform(-2.6,2.6,n)
    z=rng.uniform(-1.8,1.8,end)
    ch,sh=(math.cosh,math.sinh) if new else (np.cosh,np.sinh)
    t[sink:]=np.repeat([T*ch(B) for T,B in pairs],K)
    x[sink:]=np.repeat([T*sh(B) for T,B in pairs],K)
    r2=np.random.default_rng([20261228,3517,int(new),n,g])
    m=n//8
    t=np.r_[t,r2.uniform(0,5,m)]; x=np.r_[x,r2.uniform(2.6,3.25,m)]
    z=np.r_[z,r2.uniform(-1.8,1.8,m)]
    i,j,c=enumerate_edges(t,x,z,r,sink,end)
    p,q,d=ordered_edges(i,j,c,(i>=end)|(j>=end))
    chunks=[]
    for a in range(end,len(t)):
        dt=t[a]-t[:a]; dx=x[a]-x[:a]; dz=z[a]-z[:a]
        ok=(abs(dz)<=r)&(abs(dx)<abs(dt))
        ok[sink:end] &= (dt[sink:end]<0)
        b=np.flatnonzero(ok)
        mid=.5*(z[a]+z[b])
        th=dt[b]*np.cosh(mid)-dx[b]*np.sinh(mid)
        xh=dx[b]*np.cosh(mid)-dt[b]*np.sinh(mid)
        diff=dz[b]
        f=np.divide(np.sinh(diff),diff,out=np.ones_like(diff),where=diff!=0.)
        E=(th**2+xh**2)*f+diff**2
        keep=E<=r**2; b=b[keep]; forward=dt[b]>0
        chunks.append((np.where(forward,b,a),np.where(forward,a,b),E[keep]))
    u,v,e=[np.concatenate(tmp) for tmp in zip(*chunks)]
    ix=np.lexsort((v,u))
    assert np.array_equal(u[ix],p) and np.array_equal(v[ix],q)
    err=np.max(abs(e[ix]-d))
    assert err<1.e-11
    print(name,g,len(p),'extra eligible edges. Max squared-cost difference',err)

def tables():
    text=(ROOT/'data'/'v02_scores.txt').read_text()
    printed=[[s.strip() for s in x.strip('|').split('|')] for x in text.splitlines() if x.startswith('|')]
    with (ROOT/'results'/'paired_errors.csv').open() as f:
        measured=list(csv.DictReader(f))
    assert len(printed)==5+len(measured)==23
    for line,s in zip(printed[:5],[np.pi/np.sqrt(2),2.5,5,10,100]):
        a,d,k,_=response(s)
        assert (a==0 and line[1]=='0') or line[1]==f'{a:.6f}'
        assert line[2:]==[f'{d:.6f}',f'{k:.4f}']
    count=0
    for line,row in zip(printed[5:],measured):
        transfer=row['sample']=='transfer'
        keys=['M_H','M_W','I_H','I_W'] if transfer else ['M_H','M_rawW','M_W','I_H','I_W']
        assert line[-len(keys)-1]==row['degree']
        assert line[-len(keys):]==[f'{float(row[k]):.2f}' for k in keys]
        count+=len(keys)
    print('All',count,'Appendix B/C error entries and 15 Appendix A outputs match at printed precision.')

if __name__=='__main__':
    tables()
    for name in ['grid9000','new9000']:
        data=np.loadtxt(ROOT/'results'/(name+'_paired.csv'),delimiter=',',skiprows=1,
                        usecols=[1,6,7])
        g=int(data[np.argmax(data[:,1]-data[:,2]),0])
        for rep in sorted({0,g}):check_edges(name,rep)
