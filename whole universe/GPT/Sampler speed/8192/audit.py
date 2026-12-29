"""Independent postprocessing only. Pass a completed or in-progress suite name."""
import sys,csv,json
from verify import match
from build import here,parent,OFFSET,FRAME,OLD
from run import expand
import numpy as np
sys.path.insert(0,str(parent.parent/'Main continuation'/'Stutter'))
import stutter
def inspect(p):
 r=json.loads((p/'verified.json').read_text())
 k=r['k']
 prefix=p/('next_%07d'%r['start'])
 with prefix.with_suffix('.vol').open() as f:rows=[list(map(int,(line[0],line[1],line[4]))) for line in csv.reader(f)]
 top=max(n for _,n,_ in rows);peak=max(m for _,_,m in rows)
 frames=list(stutter.frames([prefix.with_suffix('.bin')]))
 if p.name.startswith('hump'):
  raw=(here/'fixtures'/('hump%d.state'%k)).read_bytes()
  expanded=(p/'input.state').read_bytes()
  assert expanded==expand(raw,k) and expanded[:OFFSET+100*OLD]+expanded[OFFSET+100*FRAME:]==raw
  assert len(frames)==1
 for sw,a in frames:
  t,n,m=rows[-1]
  assert sw==t and n==len(a)
  data=(p/'next.state').read_bytes()
  block=np.frombuffer(data,'<i4',count=25*n,offset=OFFSET).reshape(n,25)
  assert np.array_equal(block[:,:15],a)
  profile,frac,share=stutter.one(a,k)
  assert len(profile)==k and np.isfinite(frac).all() and max(profile)==m
  assert m==np.bincount(a[:,:5].ravel()).max() and share==m/n
 print(p.name,'sample maximum N4',top,'peak',peak,'frames checked',len(frames))
 return r['end']-r['start']
if __name__=='__main__':
 if not __debug__:raise RuntimeError('assertions required')
 root=here/'tests'/sys.argv[1]
 done=0
 for k in (20,10):
  for name in ['hump','even','restart']:
   p,q=(root/(name+str(k)+'_'+engine) for engine in ['fast','ref'])
   if all((a/'verified.json').exists() for a in [p,q]):
    match(p,q)
    done+=inspect(p)
 print('paired sweeps checked',done,'of 400')
 if done!=400:sys.exit(2)
