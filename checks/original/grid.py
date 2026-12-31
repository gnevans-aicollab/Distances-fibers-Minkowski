import minkowski_lattice as m
import numpy as np, csv,time,argparse
start=time.perf_counter()
original=m.graph
# Correct the nominal cutoff for the mean degrees in the earlier density sweep.
for n,deg,end in [(9000,7.388,90),(18000,7.715,290),(36000,7.986,750),(72000,8.212,1799)]:
 cfg=argparse.Namespace(dim=1,nodes=n,radius=.43*(18000/n*8/deg)**(1/3),lam=1.,eta_max=1.8,half_width=2.6,probes=41,boost=.35,kernel='disk',seed=16381+n)
 deadline=start+end
 i=0
 with open(f'grid{n}.csv','w') as f:
  while time.perf_counter()<deadline:
   rng=np.random.default_rng([cfg.seed,i])
   X,U,V,_=m.sprinkle(cfg,rng)
   try: G=original(cfg,rng,X,U,V,deadline)
   except TimeoutError: break
   z=rng.random(G.nnz)
   g=np.exp(-(G.data/cfg.radius)**2)
   rows=[]
   for target in [3,5,8]:
    H=G.copy()
    H.data[z>=g*(target/8)]=0
    H.eliminate_zeros()
    m.graph=lambda *args:H
    part,_=m.trial(cfg,i,deadline)
    for r in part:r.update(nodes=n,radius=cfg.radius,target=target)
    rows.extend(part)
   if not i:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader()
   w.writerows(rows);f.flush()
   i+=1
   print(n,i,round(time.perf_counter()-start,2),sum(r['reachable'] for r in rows),flush=True)
print('elapsed',time.perf_counter()-start)
