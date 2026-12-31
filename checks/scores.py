from control import np, OUT, T, F, csv, LEVELS
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
names=['Fiber graph','Fixed frame (Sonnet)','Same edges, fixed frame','Fixed frame (adjusted cutoff)']
a,b=[np.load(OUT/(x+'.npy')) for x in ['grid9000','new9000']]
assert np.isfinite(a).all() and np.isfinite(b).all()
train=np.isin(T,[1,1.5,2])
post=T>np.pi/np.sqrt(2)
def resample(y,rng):
    n=len(y)
    w=np.vstack([np.ones(n),rng.multinomial(n,np.full(n,1/n),10000)])/n
    return lambda z:(w@z.reshape(n,-1)).reshape((-1,)+z.shape[1:])
rng=np.random.default_rng([20261228,372])
fit,ev=resample(a,rng),resample(b,rng)
x=a[:,:,:,1:][...,train]
k=fit((x*T[train]).sum(-1))/fit((x*x).sum(-1))
mu=ev(b[:,:,:,1:])
B=mu/T/(mu[...,5:6]/2)
def loss(g):return 100*abs(k[...,None]*mu[...,post]/g[post]-1).mean(-1)
mf,mt=loss(F),loss(T)
gap=mt-mf
def ci(x):return [x[0],*np.quantile(x[1:],[.025,.975])]
with open(OUT/'scores.csv','w') as f,open(OUT/'profiles.csv','w') as p:
    w=csv.writer(f);v=csv.writer(p)
    w.writerow('model degree eval_degree k B5 lo hi Mf MT gap gap_lo gap_hi'.split())
    v.writerow('model degree T W W_over_T B B_lo B_hi f_over_T'.split())
    for j in range(4):
        for d,l in enumerate(LEVELS):
            z=B[:,j,d]
            w.writerow([names[j],l,b[:,j,d,0].mean(),k[0,j,d],*ci(z[:,-1]),mf[0,j,d],mt[0,j,d],*ci(gap[:,j,d])])
            for i,t in enumerate(T):v.writerow([names[j],l,t,mu[0,j,d,i],mu[0,j,d,i]/t,*ci(z[:,i]),F[i]/t])
            print(names[j],l,'B5, Mf, MT, gap and CI',np.round([*ci(z[:,-1]),mf[0,j,d],mt[0,j,d],*ci(gap[:,j,d])],4),'max pre deviation',max(abs(z[0,~post]-1)))
# Hold the retained routes fixed and change only the cost assigned to each edge.
# The same bootstrap multiplicities apply to the two designs at both times.
with open(OUT/'paired_difference.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['degree','B5_same_edges_minus_fiber','p025','p975'])
    for d,level in enumerate(LEVELS):
        val=ci(B[:,2,d,-1]-B[:,0,d,-1])
        w.writerow([level,*val])
        print('Paired B(5) difference at degree',level,'and CI',np.round(val,5))
fig,axes=plt.subplots(1,3,figsize=(11.8,4.6),sharey=True)
fig.subplots_adjust(left=.074,right=.98,top=.735,bottom=.265,wspace=.115)
colors=['#006b69','#ae4c18','#6750a4']
s=np.linspace(T[6],5,151)
from scipy.special import ellipk,ellipe
from scipy.optimize import brentq
def law(t):
    b=brentq(lambda b: np.sqrt(2)*(2*ellipe(-b*b)-ellipk(-b*b))-t,0,4)
    return np.sqrt(2+4*b*b)*ellipk(-b*b)/t
curve=[law(t) for t in s]
for d,ax in enumerate(axes):
    ax.set_title(f'Target out-degree {LEVELS[d]}',loc='left',fontsize=11,color='#18344c')
    ax.set_xlim(.62,5.13);ax.set_xticks(range(1,6))
    ax.set_ylim(.76,max(1.045,B[0].max()+.018))
    ax.spines[:].set_visible(False);ax.grid(axis='y',color='#e4eaec')
    ax.tick_params(length=0,pad=5,labelsize=9)
    ax.axvline(T[6],color='#a8b2bb',ls=':',lw=1.2)
    ax.axhline(1,color='#455363',ls='--',lw=1.2,label='Linear law')
    ax.plot(np.r_[.75,s],np.r_[1,curve],color='#162838',lw=1.6,label='Fiber law')
    for j in [2,1,0]:
        ax.plot(T,B[0,j,d],marker=['o','s','^'][j],markersize=4,lw=1.4,c=colors[j],label=names[j])
    ax.set_xlabel('Proper time  T',fontsize=10)
axes[0].set_ylabel('Relative cost per unit time  B(T)',fontsize=10)
fig.text(.055,.912,'What changes when the measuring frame is fixed?',fontsize=17,weight='bold',color='#18344c')
fig.text(.055,.841,'Mean cost per unit time divided by its value at T = 2.  Dotted lines mark the continuum threshold.',fontsize=11,color='#445666')
h,l=axes[0].get_legend_handles_labels()
fig.legend(h[::-1],l[::-1],ncol=5,loc='lower center',bbox_to_anchor=(.5,.083),frameon=False,fontsize=10)
fig.text(.055,.035,'32 evaluation draws   /   9,000 interior vertices   /   41 probes per endpoint   /   Lines between simulated points guide the eye.',fontsize=9,color='#445666')
for ext in ['png','pdf']:fig.savefig(OUT/('control.'+ext),dpi=200)
