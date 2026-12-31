import numpy as np, csv,zipfile
import matplotlib.pyplot as plt
rng=np.random.default_rng(301)
counts=[9000,18000,36000,72000]
out=[]; contrasts=[]; details=[]; boots=[]
for N in counts:
 R=list(csv.DictReader(open(f'grid{N}.csv')))
 n=len(R)//75
 assert n*75==len(R)
 def arr(k):return np.array([float(r[k] or 'nan') for r in R]).reshape(n,3,25)
 A=arr('reachable');H=arr('hops');W=arr('weighted')
 for M in H,W:assert (np.diff(np.nan_to_num(M,nan=1e6),axis=1)<=1e-8).all()
 T=arr('tau')[0,0,:13];D=arr('theory')[0,0,:13]
 cal=np.isin(T,[1,1.5,2])
 def stats(h,w):
  c=h[:,:,cal]
  k=np.nansum(c*T[cal],axis=(0,2))/np.nansum(c*c,axis=(0,2))
  err=100*(np.nanmean(h,axis=0)*k[:,None]/D-1)
  we=100*(np.nanmean(w,axis=0)/D-1)
  return np.array([abs(x[:,~cal]).mean(1) for x in [err,we]]),k,err,we
 h=H[:,:,:13];w=W[:,:,:13]
 m,k,e,v=stats(h,w)
 B=np.stack([stats(h[j],w[j])[0] for j in rng.integers(n,size=(4000,n))])
 boots.append(B)
 lo,hi=np.percentile(B,[2.5,97.5],axis=0)
 degree=arr('degree').mean(axis=(0,2))
 for i,t in enumerate([3,5,8]):
  out.append([N,t,n,degree[i],int(A[:,i].sum()),25*n,k[i],m[0,i],lo[0,i],hi[0,i],m[1,i],lo[1,i],hi[1,i],float(R[0]['radius'])])
  for j,x in enumerate(T):details.append([N,t,x,int(cal[j]),D[j],e[i,j],v[i,j]])
 for i,j in [(0,1),(1,2),(0,2)]:
  contrasts.append([N,[3,5,8][i],[3,5,8][j],m[0,i]-m[0,j],*np.percentile(B[:,0,i]-B[:,0,j],[2.5,97.5])])
 print(N,n,degree.round(2),A.sum(),m.round(3),np.stack((lo[0],hi[0])).round(2))
for name,labels,rows in [('grid_summary','nodes target graphs degree reached total length_per_hop hops_MAPE low95 high95 weighted_MAPE low95_weighted high95_weighted radius',out),('contrasts','nodes first_degree second_degree difference_pp low95 high95',contrasts),('intervals','nodes target T calibration continuum signed_hop_pct signed_weighted_pct',details)]:
 with open(name+'.csv','w') as f:
  writer=csv.writer(f);writer.writerow(labels.split());writer.writerows(rows)
fig,axes=plt.subplots(1,2,figsize=(11,5.6))
fig.subplots_adjust(left=.075,right=.97,top=.73,bottom=.23,wspace=.19)
fig.text(.073,.91,'Does increasing density reduce distance error?',size=19,weight='bold',color='#17324a')
fig.text(.074,.84,'1+1 dimensions    /    10 held-out rest intervals    /    36,000-node baseline extended to four densities',size=10)
data=np.array(out).reshape(4,3,-1)
for ax,q,title in zip(axes,[7,10],['Calibrated minimum hops','Weighted shortest path']):
 for i,(color,label) in enumerate(zip(['#ae5225','#007a77','#5146a0'],['Degree 3','Degree 5','Degree 8'])):
  pts=data[:,i,q]
  x=np.arange(4)+.045*(i-1)
  ax.plot(x,pts,'o-',color=color,label=label)
  ax.vlines(x,data[:,i,q+1],data[:,i,q+2],color=color,lw=2)
 ax.set_xticks(range(4),[f'{int(a[0]/1000)}k\n({int(a[2])})' for a in data[:,0]])
 ax.set_xlim(-.2,3.2);ax.set_ylim(bottom=0);ax.grid(axis='y',alpha=.25);ax.spines[['top','right']].set_visible(False)
 ax.set_title(title,loc='left',weight='bold',pad=10)
axes[0].set_ylabel('Mean absolute error (%)')
axes[1].legend(frameon=False,ncol=3,loc='lower right',fontsize=9)
fig.text(.075,.095,'Interior nodes per graph, with independent graph counts in parentheses. Each graph is tested at all three degrees.',size=9)
fig.text(.075,.05,'Vertical bars show pointwise 95% bootstrap intervals. Each panel uses its own vertical scale.',size=9)
fig.savefig('lattice_grid.png',dpi=170)
with zipfile.ZipFile('lattice_grid.zip','w',8) as z:
 for p in ['grid.py','minkowski_lattice.py','grid_analysis.py','grid_summary.csv','intervals.csv','contrasts.csv','grid.log','lattice_grid.png','grid_method.txt']+[f'grid{N}.csv' for N in counts]:z.write(p)
with zipfile.ZipFile('lattice_grid.zip') as z:assert z.testzip() is None
