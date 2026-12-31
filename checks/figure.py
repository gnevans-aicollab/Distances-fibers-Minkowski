"""Plot the two optimal trajectories at the same proper time in two frames."""
from window_scores import response,peak,RES
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.integrate import cumulative_simpson
from math import cosh,sinh,exp
navy='#132e44'; deep='#006862'; rust='#b84421'; gray='#526779'; dim='#8e9faf'
mpl.rcParams.update({'font.size':11,'font.family':'DejaVu Sans','text.color':navy,
    'axes.labelcolor':gray,'xtick.color':gray,'ytick.color':gray,'axes.edgecolor':dim,
    'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'pdf.fonttype':42})
T=4.5
a,D,_,xm=response(T)
# Use sinh(eta)=b sin(theta); theta decreases from pi/2 to -pi/2.
b=sinh(a); theta=np.linspace(np.pi/2,-np.pi/2,4001)
z=b*np.sin(theta)
t=cumulative_simpson((1+2*z*z)/np.sqrt(2*(1+z*z)),x=-theta,initial=0)
x=xm*np.cos(theta)
assert abs(t[-1]-T)<1.e-12
fig,axs=plt.subplots(1,2,figsize=(11.5,6.7))
fig.subplots_adjust(left=.062,right=.98,top=.795,bottom=.183,wspace=.13)
fig.text(.06,.938,'A spatial boundary can exclude one of two optimal paths',weight='bold',fontsize=18)
fig.text(.06,.883,'Both paths have the same continuum cost, 3.6945, for a proper time of 4.5 at λ = 1.',fontsize=12,color=gray)
for ax,B,title in zip(axs,[0,.35],['Rest frame  ·  β = 0','Boosted target  ·  β = 0.35']):
    ch,sh=cosh(B),sinh(B)
    xe,te=sh*T,ch*T
    m,p=-T*exp(-B)/2,T*exp(B)/2
    ax.set_aspect('equal')
    ax.set(xlim=(-2.81,3.43),ylim=(-.12,5.13),xticks=[-2,-1,0,1,2,3],yticks=[0,1,2,3,4,5])
    ax.set_xlabel('Position  $x$',labelpad=5,fontsize=11)
    ax.set_title(title,fontsize=13,pad=12,loc='left',color=navy,weight='bold')
    ax.set_axisbelow(True); ax.grid(True,color='#ebeff4',lw=.7)
    ax.fill([0,p,xe,m],[0,p,te,-m],color='#e2eef2',zorder=1)
    ax.plot([0,p,xe,m,0],[0,p,te,-m,0],color='#91aabd',lw=1.1,ls=(0,(2,3)),zorder=2)
    ax.axvspan(2.6,3.25,color='#ffebdc',alpha=.82,zorder=1.1)
    for s in [-2.6,2.6]:ax.axvline(s,lw=1.1,color='#5a6a77',ls=(0,(4,3)),zorder=2)
    ax.text(2.925,.24,'Added\nstrip',fontsize=8.8,color='#87371c',ha='center',linespacing=1.2)
    for sign in [-1,1]:
        xx,tt=sign*ch*x+sh*t,ch*t+sign*sh*x
        ax.plot(xx,tt,color=deep,lw=2.6,zorder=3)
        ax.plot(np.where(xx>2.6,xx,np.nan),tt,color=rust,lw=3.3,zorder=4)
        if sign==1:
            i=np.argmax(xx); mx=peak(T,B); assert abs(mx-xx[i])<1e-6
            ax.scatter([xx[i]],[tt[i]],s=33,facecolors=rust if B else deep,edgecolors='white',lw=.8,zorder=5)
            ax.annotate('$x_{\\max}$ = '+format(mx,'.3f'),(xx[i],tt[i]),
                 xytext=((.015,2.26) if not B else (.9,3.06)),ha='center',va='center',
                 color=rust if B else navy,fontsize=11.4,
                 arrowprops=dict(arrowstyle='-',lw=.9,color=rust if B else gray,shrinkA=4,shrinkB=5))
    ax.scatter([0,xe],[0,te],s=43,color=navy,zorder=5,clip_on=False,edgecolors='white',lw=.9)
    ax.text(xe-.18,te+.06 if B else te+.16,'Target',ha='right' if B else 'center',fontsize=10)
    ax.text(-.29,.09,'Source',ha='right',fontsize=10)
axs[0].set_ylabel('Time  $t$',labelpad=5,fontsize=11)
handles=[Line2D([],[],color=deep,lw=2.7,label='Inside original window'),Line2D([],[],color=rust,lw=3,label='Outside original window'),Line2D([],[],ls='--',color=gray,lw=1.2,label='Original limits  ±2.6'),Patch(facecolor='#e2eef2',edgecolor='#91aabd',label='Causal diamond')]
fig.legend(handles=handles,ncol=4,frameon=False,loc='lower center',bbox_to_anchor=(.5,.018),columnspacing=1.8,handlelength=2.1,fontsize=10.3)
fig.savefig(RES/'Paper_I_Boosted_Paths_2026-12-28.png',dpi=180,facecolor='white')
fig.savefig(RES/'boosted_paths.svg',facecolor='white')
fig.savefig(RES/'boosted_paths.pdf',facecolor='white')
