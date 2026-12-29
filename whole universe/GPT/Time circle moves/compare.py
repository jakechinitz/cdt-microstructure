from seams import *
from stats import rhat
import csv,numpy as np
def one(name):
 path=Path(name+'.csv');sw=int(name.split('_')[2])
 log=list(csv.DictReader(open(name+'_log.csv')))
 tr=np.genfromtxt(path,delimiter=',',names=True)
 start=int(name.split('_')[1]);rec=[]
 for i in range(1,11):
  s=i*(sw//10);p=Path(f'{name}_{s}.txt')
  K,d=data(p)
  assert verify(K,d)[0]=='ok'
  v=facets(K,1);r=tr[s//20];l=lengths(p)
  assert len(K)==r['N4'] and len(v)==r['N0'] and max(map(len,v.values()))==r['peak']
  rec.append(dict(run=name,start=start,sweep=s,N4=len(K),N0=len(v),share=r['share'],density=r['density'],dist=r['distance'],odd=l['shortest'],arrow=l['timelike_loop'],split=log[s//20-1]['split'],merge=log[s//20-1]['merge']))
 a=tr[len(tr)//2+1:]
 print(name,rec[-1]['split'],rec[-1]['merge'],[z['odd'] for z in rec],[z['arrow'] for z in rec],*[round(np.mean(a[k]),4) for k in ('N4','share','density','distance')],flush=True)
 return rec,a
def group(key,w):
 data=[]
 for s in [0,3,6]:
  rec,a=one(key.format(s))
  if w[0] is None:w[0]=csv.DictWriter(w[1],fieldnames=rec[0]);w[0].writeheader()
  w[0].writerows(rec);w[1].flush();data.append(a)
 print('rhat',*[round(rhat(np.array(data)[k]),2) for k in ('N4','share','density','distance')],flush=True)
if __name__=='__main__':
 with open('screen.csv','x',newline='') as f:
  w=[None,f]
  for key in ['v512_{}_2000_r12','old512_{}_4000_r12','v2048_{}_2000_r12']:group(key,w)
