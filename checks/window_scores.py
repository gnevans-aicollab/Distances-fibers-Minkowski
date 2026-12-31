"""Analyze paired window changes and v0.3 calibration. No graph generation."""
from window import ROOT, DESIGN, LEVELS, TOL, pairs, ref, baseline, np, csv
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import ellipk, ellipe
from math import sinh, cosh, sqrt, pi, asin, asinh, sin, exp
B=10000
SEED=20261228035
T=np.array([p[0] for p in pairs[:13]])
F=np.array([ref[t] for t in T])
train=np.isin(T,[1.,1.5,2.]); test=~train
matched=np.where(test[:-1])[0]
assert (sum(test),sum(T>pi/sqrt(2)),len(matched))==(10,6,9)
RES=ROOT/'results'

def save(name,columns,rows):
    with (RES/name).open('w',newline='') as f:
        w=csv.writer(f); w.writerow(columns.split()); w.writerows(rows)

def response(t):
    if t<=pi/sqrt(2): return 0.,t,1.,0.
    b=brentq(lambda b:sqrt(2)*(2*ellipe(-b*b)-ellipk(-b*b))-t,0,t,xtol=1.e-14)
    return asinh(b),sqrt(2+4*b*b)*ellipk(-b*b),sqrt(1+2*b*b),sqrt(2)*b

def peak(t,beta):
    # On the initially positive arc, solve 2 eta + beta = 0 for max x'.
    a,_,_,xm=response(t)
    if a<=beta/2: return t*sinh(beta)
    b=sinh(a); u=asin(sinh(beta/2)/b)
    dt=quad(lambda th:(1+2*(b*sin(th))**2)/sqrt(2*(1+(b*sin(th))**2)),0,u,epsabs=1e-13)[0]
    return sqrt(2*(b*b-sinh(beta/2)**2))*cosh(beta)+(t/2+dt)*sinh(beta)

def continuum():
    B0=.35
    save('continuum.csv','T a f inverse_slope rest_peak',
         [[t,*response(t)] for t in list(T)+[10.,100.]])
    geo=[]
    for t,beta in pairs:
        a,d,inv,xm=response(t)
        assert abs(d-ref[t])<1e-11 and a+beta<1.8 and t*cosh(beta)<=5
        pos=peak(t,beta); neg=t*sinh(beta)-pos
        assert neg>=-2.6 and (pos>2.6)==(beta>0 and t==4.5)
        geo.append([t,beta,t*cosh(beta),t*sinh(beta),-.5*t*exp(-beta),.5*t*exp(beta),neg,pos,beta-a,beta+a])
    save('geometry.csv','T beta t_end x_end left_diamond right_diamond left_arc_min right_arc_max eta_min eta_max',geo)
    print('T giving x_max = 2.6 at beta = .35:',brentq(lambda t:peak(t,B0)-2.6,4.,4.5))
    errs=[]
    for a in [.04,.5,1.25,2.]:
        b=sinh(a); c=1/sqrt(2*cosh(2*a)); s=sqrt(2)*(2*ellipe(-b*b)-ellipk(-b*b))
        D=sqrt(2+4*b*b)*ellipk(-b*b); q=s/sqrt(2)
        def ode(_,y):
            v=y[2]
            return [c*exp(2*v),c*exp(-2*v),y[3],-2*c*c*sinh(2*v)]
        sol=solve_ivp(ode,[0,2*D],[0.,0.,a,0.],method='DOP853',t_eval=[D,2*D],atol=2e-15,rtol=3e-14)
        err=abs(sol.y.T-np.array([[q,q,-a,0.],[2*q,2*q,a,0.]])).max(axis=1)
        assert sol.success and err.max()<5.e-12
        errs.append([a,*err])
    save('sol.csv','a max_half_error max_full_error',errs)
    print('Max Sol ODE residual',np.max(np.array(errs)[:,1:]))

def interval(arr):
    return np.quantile(arr,[.025,.975],axis=0)
def triple(v,dist):
    return [v,*interval(dist)]

def windows():
    rows=[]; groups={}; worst=0; nrecords=0
    for num,name in enumerate(DESIGN):
        raw=baseline(name)
        vals=np.loadtxt(RES/(name+'_paired.csv'),delimiter=',',skiprows=1,
                     usecols=range(1,11)).reshape(-1,3,25,10)
        assert len(vals)==len(raw)
        assert np.array_equal(vals[:,:,:,0],np.broadcast_to(np.arange(len(vals))[:,None,None],vals.shape[:3]))
        assert np.array_equal(vals[:,:,:,1],np.broadcast_to(np.array(LEVELS)[None,:,None],vals.shape[:3]))
        np.testing.assert_allclose(vals[:,:,:,2:4],np.broadcast_to(pairs,vals.shape[:3]+(2,)),rtol=0,atol=0)
        np.testing.assert_allclose(vals[:,:,:,5],raw[:,:,:,2],rtol=0,atol=TOL)
        assert np.array_equal(vals[:,:,:,7],raw[:,:,:,3])
        assert np.all(abs(vals[:,:,:23,5]-vals[:,:,:23,6])<TOL)
        assert np.all(vals[:,:,:23,7]==vals[:,:,:23,8])
        assert np.all(vals[:,:,:,5]+TOL>=vals[:,:,:,6]) and np.all(vals[:,:,:,7]>=vals[:,:,:,8])
        n=len(vals); nrecords+=n*75
        worst=max(worst,vals[:,:,:,9].max())
        x=vals[:,:,-2:,:]
        delta=100*(x[:,:,:,5]-x[:,:,:,6])/x[:,:,:,4]
        H=x[:,:,:,7]-x[:,:,:,8]
        ret=(x[:,:,:,5]-x[:,:,:,6])>TOL
        d0=100*(x[:,:,:,5]-vals[:,:,10:12,5])/x[:,:,:,4]
        groups[name]=(delta,ret,H,d0)
        rng=np.random.default_rng([SEED,num,1])
        w=rng.multinomial(n,np.full(n,1/n),size=B)/n
        bs=(w@delta.reshape(n,-1)).reshape(B,3,2)
        for j,degree in enumerate(LEVELS):
            for k,t in enumerate([4.,4.5]):
                ds=delta[:,j,k]
                rows.append([name,degree,t,n,ret[:,j,k].sum(),int((H[:,j,k]>0).sum()),
                    *triple(ds.mean(),bs[:,j,k]),ds.max(),d0[:,j,k].mean(),(d0[:,j,k]-ds).mean()])
    head='sample degree T draws lower_W lower_H mean_delta_pct_f p025 p975 max_delta_pct_f mean_old_minus_rest_pct_f mean_wide_minus_rest_pct_f'
    save('window_by_cell.csv',head,rows)
    rng=np.random.default_rng([SEED,123,1])
    summary=[]; paired=[]
    for names,label in [(list(DESIGN)[:4],'archived'),(['new9000'],'separate'),(list(DESIGN),'combined')]:
        delta,ret,H,d0=[np.concatenate([groups[g][i] for g in names]) for i in range(4)]
        n=len(delta); bs=np.zeros((B,3,2)); bs0=np.zeros_like(bs)
        for name in names:
            x=groups[name][0]; m=len(x)
            cnt=rng.multinomial(m,np.full(m,1/m),size=B)
            bs+=(cnt@x.reshape(m,-1)).reshape(B,3,2)/n
            bs0+=(cnt@groups[name][3].reshape(m,-1)).reshape(B,3,2)/n
        for j,degree in enumerate([*LEVELS,'all']):
            idx=[j] if j<3 else [0,1,2]
            for k,t in enumerate([4.,4.5]):
                ds=delta[:,idx,k]; olddiff=d0[:,idx,k]
                summary.append([label,degree,t,n,ds.size,ret[:,idx,k].sum(),int((H[:,idx,k]>0).sum()),
                    *triple(ds.mean(),bs[:,idx,k].mean(axis=1)),ds.max(),olddiff.mean(),(olddiff-ds).mean()])
                paired.append([label,degree,t,n,
                    *triple(olddiff.mean(),bs0[:,idx,k].mean(axis=1)),
                    *triple((olddiff-ds).mean(),(bs0[:,idx,k]-bs[:,idx,k]).mean(axis=1)),
                    *triple(ds.mean(),bs[:,idx,k].mean(axis=1))])
    save('window_summary.csv',head.replace('draws','draws queries'),summary)
    save('paired_boost.csv','sample degree T draws before before_lo before_hi after after_lo after_hi drop drop_lo drop_hi',paired)
    print('Verified',nrecords,'answers. Largest |W - stored W|',worst)

def scores(x,y,sel,ev):
    # x and y are arrays indexed [draw, level, target, (W,H)]. Weights
    # sel and ev sum to 1 per row, one row per resample.
    c=x[:,:,train,:]
    coeff=(sel@(c*T[train][None,None,:,None]).sum(axis=2).reshape(len(x),6))/(sel@(c*c).sum(axis=2).reshape(len(x),6))
    coeff=coeff.reshape(-1,3,1,2)
    z=y[:,:,test,:]/F[test][None,None,:,None]
    mu=(ev@z.reshape(len(y),-1)).reshape(-1,3,10,2)
    M=100*abs(mu*coeff-1).mean(axis=2)
    R=100*abs(mu[:,:,:,0]-1).mean(axis=2)
    # Mean absolute individual error, in batches to bound memory.
    I=np.empty_like(M)
    for lo in range(0,len(ev),100):
        ix=slice(lo,lo+100)
        ie=abs(z[None,:,:,:,:]*coeff[ix,None,:,:,:]-1).mean(axis=3)
        I[ix]=100*np.einsum('bd,bdjk->bjk',ev[ix],ie)
    assert (I+1.e-9>=M).all()
    return M,I,R

def bars():
    rows=[]; bdata=[]; rng=np.random.default_rng([SEED,2])
    for name in [*DESIGN,'transfer']:
        separate=name=='transfer'
        x=baseline('grid9000' if separate else name)[:,:,:13,2:]
        y=baseline('new9000')[:,:,:13,2:] if separate else x
        def w(n): return np.vstack((np.ones(n)/n,rng.multinomial(n,np.full(n,1/n),size=B)/n))
        a=w(len(x)); b=w(len(y)) if separate else a
        M,I,R=scores(x,y,a,b)
        for j,deg in enumerate(LEVELS):
            def tri(x): return triple(x[0],x[1:])
            md=M[:,j,1]-M[:,j,0]; di=I[:,j,1]-I[:,j,0]
            rows.append([name,deg,*tri(M[:,j,1]),*tri(R[:,j]),*tri(M[:,j,0]),*tri(md),
                            *tri(I[:,j,1]),*tri(I[:,j,0]),*tri(di)])
            if separate:print('Transfer',deg,'M H-W',tri(md),'I H-W',tri(di))
        if name=='grid72000':
            diff=M[:,1,1]-M[:,0,0]
            print('Mixed-row comparison M(H deg5) - M(W deg3)',tri(diff))
            save('mixed.csv','name estimate p025 p975',[['M_H5_minus_M_W3_72000',*tri(diff)]])
        # Train on the same rest times. Report matched M for each frame.
        st=x[:,:,train,0]
        k=(st*T[train]).sum(axis=(0,2))/(st**2).sum(axis=(0,2))
        Y=baseline('new9000' if separate else name)[:,:,:,2]*k[None,:,None]
        rest=Y[:,:,matched].mean(axis=0); mov=Y[:,:,13+matched].mean(axis=0)
        for j,deg in enumerate(LEVELS):
            bdata.append([name,deg,k[j],*(100*abs(r[j]/F[matched]-1).mean() for r in [rest,mov]),
                100*(abs(rest[j]-mov[j])/F[matched]).mean()])
    heading='sample degree '+' '.join(c+' '+c+'_lo '+c+'_hi' for c in ['M_H','M_rawW','M_W','M_H_minus_W','I_H','I_W','I_H_minus_W'])
    save('paired_errors.csv',heading,rows)
    save('matched.csv','sample degree k_W M_rest M_boost mean_absolute_shift_pct_f',bdata)
    print('Matched transfer',bdata[-3:])

if __name__=='__main__':
    continuum(); windows(); bars()
