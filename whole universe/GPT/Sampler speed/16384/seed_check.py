"""Build and validate four starting states only. All native calls have maxs=0."""
from stress_start import *
import queue_large as q
def load(out,k,stem,seed,engine):
 exe=here/(engine+str(k))/'native.exe'
 assert sha(exe)==json.loads((exe.parent/'manifest.json').read_text())['exe']
 path=out/(engine+'.state')
 if not path.exists():
  args=[str(exe),engine,stem,str(seed),'1e9','0','16384','1','-']
  with (out/(engine+'.err')).open('xb') as f:
   sp.run(args,cwd=out,check=True,stderr=f,stdout=sp.DEVNULL,stdin=sp.DEVNULL,env={a:b for a,b in os.environ.items() if a not in ('KK','DD','LL')},creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
 assert 'sweep 0 ' in (out/(engine+'.err')).read_text()
 return path.read_bytes()
def identical(a,b):
 assert a[:144]==b[:144] and a[152:]==b[152:]
def prepare(k,s):
 out=base/(s+str(k))
 save(out/'angle.dat',(here/'angle.dat').read_bytes())
 if s=='stutter':
  txt,wind,profile,cuts=make(k)
  save(out/'initial.txt',txt);save(out/'initial.wind',wind)
  stem='initial';seed=16384900+k
 else:
  src,seed,_=q.setup(k,s)
  stem={20:'=14',30:'=11'}[k]
 a,b=[load(out,k,stem,seed,e) for e in ('wide','ref')]
 identical(a,b)
 stats=validate(a,k)
 stats.update(seed=seed,sha=sha(out/'wide.state'),sweeps=0)
 print(out.name,stats,flush=True)
 assert stats['parity']==0 and max(stats['order'])<1024
 if s=='stutter':
  assert any(np.array_equal(np.roll(profile,i),stats['order']) for i in range(k))
  assert stats['T']<-.30 and stats['rank']>.95 and stats['pieces']==16380
  stats['subdivisions']=cuts
 else:
  if src:identical(a,src.read_bytes())
  assert len(set(stats['volumes']))==1 and len(set(stats['order']))==1
 return stats
if __name__=='__main__':
 assert __debug__
 rows={s+str(k):prepare(k,s) for k in (20,30) for s in ('stutter','even')}
 save(base/'seeds.json',json.dumps(rows,indent=1).encode())
