import numpy as np,sys,csv,math
from pathlib import Path
from launch_fixed import names,ts
for folder in ['Simplex without slices','Corrected universe screen','Local time trades','Causal sampler audit','Independent universe tests']:
 sys.path.insert(0,str((Path('..')/folder).resolve()))
from stats import rhat
def measure(t,n,rep=0):
 a=[np.genfromtxt(f'u{t}_{s}_{n}_{rep}.csv',delimiter=',',names=True) for s in names]
 z=np.array([q[len(q)//2+1:] for q in a])
 fields=['N4','N0','share','density','distance','noninteger']
 r={k:rhat(z[k]) for k in fields}
 print(t,n,'R',*[round(r[k],2) for k in fields],flush=True)
 out=[]
 for j,s in enumerate(names):
  u=z[j];h=len(u)//2
  row=dict(target=t,sweeps=n,start=s,**{k:np.mean(u[k]) for k in fields})
  row.update({k+'_drift':u[k][h:].mean()-u[k][:h].mean() for k in fields})
  row.update({k:int(a[j][-1][k]) for k in ['ordinary_long','ordinary_short','sreject','mreject','accepted','splits','merges']})
  out.append(row)
  print(s,*[round(row[k],4) for k in fields],flush=True)
 return out,dict(target=t,sweeps=n,**r)
def save(fn,z):
 with open(fn,'x',newline='') as f:
  w=csv.DictWriter(f,fieldnames=z[0]);w.writeheader();w.writerows(z)
if __name__=='__main__':
 r=[];a=[]
 for t,n in ([(t,1200) for t in ts] if len(sys.argv)==1 else [(512,6000),(1024,4000)]):
  rows,test=measure(t,n);a+=rows;r.append(test)
  if n!=1200:
   for s in names:
    p=Path(f'u{t}_{s}_{n}_0.csv');b=Path(f'u{t}_{s}_1200_0.csv')
    assert p.read_bytes().startswith(b.read_bytes())
 suff='' if len(sys.argv)==1 else '_extended'
 save('summary'+suff+'.csv',a);save('rhat'+suff+'.csv',r)
