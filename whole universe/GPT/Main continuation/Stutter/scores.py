from pathlib import Path
import numpy as np, math,json,csv
from stutter import act
x=np.arange(6)-2.5
X=np.stack([np.ones(6),x,x*x],1)
H=np.eye(6)-X@np.linalg.pinv(X)
s=np.array([1,-1]*3)
g=np.random.default_rng(0)
pm=np.array([g.permutation(6) for _ in range(300)])
def score(m):
 m=np.asarray(m,dtype=float)
 n=len(m);p=m.argmax()
 T=np.log((m[(p-1)%n]+m[(p+1)%n]+1e-9)/(m[(p-2)%n]+m[(p+2)%n]+1e-9))
 w=m[(np.arange(n)[:,None]+np.arange(6))%n]
 v=w[w.sum(1).argmax()]
 if v.min()<=0:return [T,np.nan,np.nan,float(T<0)]
 r=H@np.log(v);z=abs(r@s);q=abs((r[pm]@H)@s)
 return [T,z/6,np.mean(q<z)+.5*np.mean(q==z),float(T<0)]
def stat(x):
 x=np.array(x);x=x[np.isfinite(x)]
 if not len(x):return [None,None,0]
 looks=len(x)/act(x) if np.ptp(x)>0 else len(x)
 return [round(float(x.mean()),5),round(float(x.std()/np.sqrt(looks)),5),round(looks,1)]
def summary(name,v,show=True):
 n=len(v);a=n//3;b=2*n//3
 r={}
 for key,chunk in [('first',v[:a]),('middle',v[a:b]),('last',v[b:]),('retained',v[a:])]:
  r[key]=dict(zip(['T','amplitude','rank','negative'],map(stat,np.array(chunk).T)))
 if show:
  z=r['retained']
  print(name,n,'T, amplitude, rank, T<0 (mean, SE, ESS):',list(z.values()),'T thirds:',[r[k]['T'][0] for k in ('first','middle','last')],flush=True)
 return r
def compare(a,b):
 z={}
 for key,sign in [('T',-1),('amplitude',1),('rank',1)]:
  x,u,_=a['retained'][key];y,v,_=b['retained'][key]
  z[key]=round(sign*(x-y)/math.hypot(u,v),2) if u and v else None
 return z
if __name__=='__main__':
 root=Path('C:/cdt_phase_test/large_volume_2026-12-08/runs')
 out={}
 for name in ('C15','C40','H1','H2','H3','H4','H5'):
  rows=list(map(json.loads,(root/name/'op2_log.jsonl').read_bytes().splitlines()))
  assert all(a['sweep']<b['sweep'] for a,b in zip(rows,rows[1:]))
  assert all(len(r['O'])==80 and min(r['O'])>0 for r in rows)
  out[name]=summary(name,[score(r['O']) for r in rows])
 print('C15 vs C40',compare(out['C15'],out['C40']))
 with open('archive.json','x') as f:json.dump(out,f,indent=1)
