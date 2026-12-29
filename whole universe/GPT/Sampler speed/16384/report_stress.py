"""Read verified 16384 outputs only, reporting current widths and stuttering."""
from queue_stress import lanes,restore,base_main as prev,status
import sys, os, csv,json
from pathlib import Path
for var in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[var]='1'
sys.path.insert(0,str(prev/'Twenty'))
sys.path.insert(0,str(prev/'Stutter'))
from stutter import one,frames
from scores import summary,score
from width import fw,pe
import numpy as np
def report(k,s):
 _,_,base,off,done=restore(k,s)
 if not done:return
 data=[];vol=[]
 for p in sorted(base.glob('block_*.json')):
  r=json.loads(p.read_text())
  if r['completed']>done:break
  pre=base/r['dir']/('next_%07d'%r['start'])
  with pre.with_suffix('.vol').open() as f:vol.extend([[int(t[0])-off,*map(int,t[5:])] for t in csv.reader(f)])
  for i,a in frames([pre.with_suffix('.bin')]):
   m,f,pk=one(a,k)
   data.append((i-off,score(m)))
 assert [u[0] for u in data]==list(range(200-off%200,done+1,200))
 assert [u[0] for u in vol]==list(range(10,done+1,10))
 V=np.array(vol[len(vol)//3:])[:,1:]
 print(base.name,'sweeps',done,'frames',len(data),'effective layers %.2f; FWHM %.2f'%(pe(V,16).mean(),fw(V).mean()))
 if len(data)>=9:summary(base.name,[u[1] for u in data])
if __name__=='__main__':
 status()
 for k,s in lanes:report(k,s)
