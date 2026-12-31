"""Cross-check the continuum and summarize the frozen graph data, Python 3.10+."""
from replicate import pairs,ref,TC,times
from pathlib import Path
from collections import defaultdict
import numpy as np
import scipy,sys,csv,math
from scipy.special import ellipk,ellipe
from scipy.integrate import quad, solve_ivp

def response(a):
    b=np.sinh(a)
    def integral(p):
        return quad(lambda u:(1+2*(b*np.sin(u))**2)**p/np.sqrt(1+(b*np.sin(u))**2),
                    0,np.pi/2,epsabs=1e-13,epsrel=1e-13)[0]
    return np.sqrt(2)*np.array([integral(1),np.sqrt(1+2*b*b)*integral(0)])
def periods(a):
    m=np.tanh(a)**2
    return np.array([(4*ellipe(m)-2*(1-m)*ellipk(m))/np.sqrt(2*(1-m)),np.sqrt(2*(1+m))*ellipk(m)])
def checks():
    err=np.max([np.abs(periods(a)/response(a)-1) for a in np.linspace(0.,4.26,101)],axis=0)
    print('Sol elliptic identities, 101 points, max relative errors',err)
    assert np.max(err)<2e-12
    res=0.; slope=0.
    for a in [.04,.5,1.25,2.0]:
        t,d=response(a); q=t/math.sqrt(2); p=1/np.sqrt(2*np.cosh(2*a))
        def ode(s,y):
            x,y,z,v=y
            return (p*np.exp(2*z),p*np.exp(-2*z),v,-2*p*p*np.sinh(2*z))
        sol=solve_ivp(ode,(0,2*d),(0.,0.,a,0.),t_eval=[d,2*d],method='DOP853',rtol=3e-14,atol=1e-15)
        assert sol.success
        res=max(res,np.max(abs(sol.y.T-np.array([[q,q,-a,0.],[2*q,2*q,a,0.]]))))
        dt,dd=response(a+1e-5)-response(a-1e-5)
        slope=max(slope,abs(dd/dt-1/np.sqrt(np.cosh(2*a))))
    print('Sol ODE half/full periods, max absolute error',res)
    print('Response derivative, max absolute finite-difference error',slope)
    assert res<5e-11 and slope<5e-9

def analyze(path):
    groups=defaultdict(dict)
    with path.open() as stream:
        for r in csv.DictReader(stream):
            g,j,t,b=int(r['trial']),int(r['target']),float(r['tau']),float(r['boost'])
            assert (t,b) in pairs and (t,b) not in groups[g,j]
            assert abs(float(r['theory'])-ref[t])<1e-11
            groups[g,j][t,b]=r
            if int(r['reachable']):
                assert ref[t]-1e-10<=float(r['weighted'])<=float(r['radius'])*float(r['hops'])+1e-10
    ids=sorted(set(g for g,j in groups))
    assert len(groups)==3*len(ids) and all(set(gr)==set(pairs) for gr in groups.values())
    for g in ids:
        for p in pairs:
            for key in ['hops','weighted']:
                a,b,c=[float(groups[g,j][p][key] or 'inf') for j in (3,5,8)]
                assert a>=b-1e-10 and b>=c-1e-10
    for j in [3,5,8]:
        rec=[groups[g,j] for g in ids]
        rows=[r for gr in rec for r in gr.values()]
        degree=np.mean([float(gr[1.,0.]['degree']) for gr in rec])
        reach=sum(int(r['reachable']) for r in rows)
        result=[path.stem,j,len(ids),degree,reach,len(rows),float(rows[0]['radius'])]
        for key in ['hops','weighted']:
            def sample(t):
                return [float(gr[t,0.][key]) for gr in rec if int(gr[t,0.]['reachable'])]
            train=(1.,1.5,2.)
            coef=sum(t*y for t in train for y in sample(t))/sum(y*y for t in train for y in sample(t))
            ratios=np.array([np.mean(sample(t))/ref[t] for t in times if t not in train])
            result.extend([coef,np.mean(abs(coef*ratios-1))*100])
            if key=='weighted': result.append(np.mean(abs(ratios-1))*100)
        print('%s %d %d %.3f %d/%d R=%.6f kH=%.6f H=%.4f kW=%.6f W=%.4f rawW=%.4f'%tuple(result))
        yield result

if __name__=='__main__':
    print('Python',sys.version.split()[0],'NumPy',np.__version__,'SciPy',scipy.__version__)
    checks()
    with open('summary.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow('sample target trials out_degree reached total cutoff kH scaled_H_pct kW scaled_W_pct raw_W_pct'.split())
        for name in ['grid9000','grid18000','grid36000','grid72000','new9000']:
            out.writerows(analyze(Path('data')/(name+'.csv')))
