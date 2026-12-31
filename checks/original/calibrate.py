import csv,numpy as np
with open('calibration.csv','w') as f:
 w=csv.writer(f);w.writerow('N degree measure scale MAPE below critical above signed_boost_gap_pct'.split())
 for n in [9000,18000,36000,72000]:
  rows=list(csv.DictReader(open(f'grid{n}.csv')))
  def a(k):return np.array([float(r[k]) for r in rows]).reshape(-1,3,25)
  t=a('tau')[0,0,:13];d=a('theory')[0,0,:13]
  c=np.isin(t,[1,1.5,2])
  for j in range(3):
   for key in ('hops','weighted'):
    y=a(key)[:,j];z=y[:,:13][:,c]
    s=(z*t[c]).sum()/(z*z).sum()
    e=100*(s*y.mean(0)[:13]/d-1)
    gap=100*s*((y[:,13:]-y[:,:12])/d[:12]).mean()
    w.writerow([n,3+j*2+(j==2),key,s,abs(e[~c]).mean(),abs(e[[0,2,4]]).mean(),e[6],abs(e[7:]).mean(),gap])
    print(n,j,key,*np.round([s,abs(e[~c]).mean(),abs(e[[0,2,4]]).mean(),e[6],abs(e[7:]).mean(),gap],3))
