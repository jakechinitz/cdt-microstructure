from build import here,save,sha
import sys,os,subprocess as sp, time, re,json,struct
from pathlib import Path
root=here/'lab'
timers='sweepR tent_step trade block attemptC step batch digest choices transferT transferS phaseR measure2 countpart doit touched cone addc delc star plan_splitC plan_joinC split_ merge_ signs sphere_ only link_ok'.split()
def change(s,p,version):
 if version.startswith('prof'):
  for i,name in enumerate(timers):
   s=re.sub(r'(static (?:inline )?\w+ '+name+r'\([^;{}]*\)\s*\{)',r'\1'+' ZT('+str(i)+');',s)
  if p.name=='longk.c':
   s='''#include <stdio.h>
typedef unsigned long long Ticks;
static Ticks selft[64],totalt[64],nc[64],cycles;
static int running=63;
typedef struct{int old,j;Ticks start;} Watch;
static Watch go(int j){Watch w={running,j,__builtin_readcyclecounter()};running=j;return w;}
static void leave(Watch*w){Ticks d=__builtin_readcyclecounter()-w->start; nc[w->j]++;totalt[w->j]+=d;selft[w->j]+=d;selft[w->old]-=d;running=w->old;}
#define ZT(j) Watch t_prof __attribute__((cleanup(leave)))=go(j)
'''+s
  if p.name=='longrun_k.h':
   s=s.replace('double s0=hd.secs;', 'double s0=hd.secs;cycles=__builtin_readcyclecounter();').replace('hd.secs=s0+',r'''cycles=__builtin_readcyclecounter()-cycles;
 for(int j=0;j<63;j++)if(nc[j])fprintf(stderr,"P %d %llu %.2f %.2f\n",j,nc[j],100.*selft[j]/cycles,100.*totalt[j]/cycles);
 hd.secs=s0+''')
 if version not in ('prof','fast'):
  from guarded import alter
  s=alter(s,p,version)
 return s
def compile_next(version,k):
 src=here/('fast'+k)
 if version=='fast':return src/'native.exe'
 out=root/(version+k)
 for f in src.rglob('*'):
  if f.suffix in ('.c','.h'):save(out/f.relative_to(src),change(f.read_text(),f,version).encode())
 exe=out/'native.exe'
 if not exe.exists():
  zig=Path(os.environ['TEMP'])/'SolNativeCompiler_20261226/ziglang/zig.exe'
  sp.run([str(zig),'cc','-O3','-march=native','Volume transfer/longk.c','-o','native.exe'],cwd=out,check=True,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
 return exe
def trial(version,k,shape,length):
 from run import decode,check
 exe=compile_next(version,k)
 p=root/'trials'/(version+k+'_'+shape+'_'+str(time.time_ns()))
 p.mkdir(parents=True)
 src=here/'tests'/'suite_1798384989281650200'/ (shape+k+'_fast')/'next.state'
 raw=src.read_bytes()
 t=decode(raw,int(k))[0]
 save(p/'angle.dat',(here/'angle.dat').read_bytes())
 args=[str(exe),'next','=10','123','1e9',str(t+length),'8192','1',str(src)]
 env={a:b for a,b in os.environ.items() if a not in ['LL','KK','DD']}
 ts=time.perf_counter()
 with (p/'err').open('xb') as f:
  with sp.Popen(args,cwd=p,stderr=f,env=env,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW) as pr:
   pr.wait()
   import ctypes as ct
   vals=[ct.c_ulonglong() for _ in range(4)]
   assert ct.windll.kernel32.GetProcessTimes(ct.c_void_p(int(pr._handle)),*(ct.byref(z) for z in vals))
   cpu=(vals[2].value+vals[3].value)*1.e-7
 wall=time.perf_counter()-ts
 if pr.returncode:raise RuntimeError(p,(p/'err').read_text()[-400:])
 check(p,int(k),t,t+length,8192)
 for l in sorted([l.split() for l in (p/'err').read_text().splitlines() if l.startswith('P ')],key=lambda a:-float(a[3])):
  print('%16s %9s %6s %6s'%(timers[int(l[1])],*l[2:]))
 print(p.name,'cpu',round(cpu,3),'wall',round(wall,2),flush=True)
 rec=dict(version=version,k=k,shape=shape,length=length,path=str(p),cpu=cpu,wall=wall,exe=sha(exe),input=sha(src))
 log=root/'results.jsonl'
 if log.exists():
  for r in map(json.loads,log.read_text().splitlines()):
   if r['version']=='fast' and all(r[a]==rec[a] for a in ('k','length','input','shape')):
    for f in p.glob('next*'):
     x=f.read_bytes();y=(Path(r['path'])/f.name).read_bytes()
     if f.suffix=='.state':x=x[:144]+x[152:];y=y[:144]+y[152:]
     assert x==y,f.name
    print('exact match, CPU ratio',round(r['cpu']/cpu,3),flush=True)
    break
 with log.open('a') as f:print(json.dumps(rec),file=f)
if __name__=='__main__':
 for s in sys.argv[3].split(','):
  for v in sys.argv[1].split(','):trial(v,sys.argv[2],s,int(sys.argv[4]))



