import sys,os,time,json,subprocess as sp,re,struct,ctypes,hashlib
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
root=Path('../Main continuation')
dirs=('Volume transfer','Local time trades','Contact bridge')
def put(p,b):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 if p.exists():assert p.read_bytes()==b,p
 else:
  with p.open('xb') as f:f.write(b)
def snapshot():
 for k in (10,20):
  base=root if k==10 else root/'Twenty'
  for d in dirs:
   for f in (base/d).iterdir():
    if f.suffix in ('.c','.h'):put(Path('ref'+str(k))/f.relative_to(base),f.read_bytes())
  for name in (['even2048','hump2048'] if k==10 else [])+['even4096','hump4096']:
   f=sorted((base/'verified').glob(name+'_*.json'))[-1]
   z=json.loads(f.read_text());raw=(base/z['state']).read_bytes()
   assert hashlib.sha256(raw).hexdigest()==z['sha256']
   lab='frozen/'+name+'x'+str(k)
   put(lab+'.state',raw);put(lab+'.json',f.read_bytes())
 put('angle.dat',(root/'angle.dat').read_bytes())
names='sweepR batch choices change cone touched addc delc star signs before testweight doit transferT transferS phaseR measure2 block trade tent_step step digest contactC plan_joinC plan_splitC only countpart link_ok intersectionC split_ merge_ sphere_'.split()
def prof(s):
 for i,n in enumerate(names):
  s=re.sub(r'(\bstatic (?:int|double|void|counts) '+n+r'\([^;{}]*?\)\s*\{)',r'\1 PROF('+str(i)+');',s)
 if 'static Web webS;' in s:s=s.replace('putState(name);','putState(name); report_prof();')
 if '#define main sampler_main' in s:
  s='''#include <stdio.h>
typedef unsigned long long tick_t;
static tick_t tick(void){return __builtin_ia32_rdtsc();}
typedef struct {int i;tick_t t;} Meter;
static tick_t exclusive[80],alltime[80],calls[80]; static tick_t lasttick;static int prev[100],cur,depth;
static Meter enter_prof(int i){
 tick_t t=tick();exclusive[cur]+=t-lasttick;lasttick=t;prev[depth++]=cur;cur=i+1;calls[cur]++;return (Meter){cur,t};
}
static void leave_prof(Meter *a){
 tick_t t=tick();exclusive[cur]+=t-lasttick;lasttick=t;alltime[cur]+=t-a->t;cur=prev[--depth];
}
#define PROF(i) Meter meter __attribute__((cleanup(leave_prof)))=enter_prof(i)
static void report_prof(void){
 const char*names[]={'''+','.join(json.dumps(n) for n in names)+'''};
 tick_t total=0;for(int i=1;i<80;i++)total+=exclusive[i];
 for(int i=1;i<80;i++)if(calls[i])fprintf(stderr,"%6.2f %6.2f %10llu %s\\n",100.*exclusive[i]/total,100.*alltime[i]/total,calls[i],names[i-1]);
}
'''+s
 return s
def build(zig,label,k,profile=False,fast=False):
 dest=Path(label)
 for d in dirs:
  for p in (Path('ref'+str(k))/d).iterdir():
   s=p.read_text()
   if fast:
    import optimize
    s=optimize.convert(p.name,s)
   if profile:s=prof(s)
   put(dest/d/p.name,s.encode())
 exe=dest/'test.exe'
 assert not exe.exists()
 sp.run([zig,'cc','-O3','-march=native',str(dest/'Volume transfer/longk.c'),'-o',str(exe)],check=True,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
def run(label,key,length,original=False,source=None):
 k=int(key.split('x')[1]);N=int(key.split('x')[0][-4:])
 exe=((root/'main.exe' if k==10 else root/'Twenty/twenty.exe') if original else Path(label)/'test.exe')
 src=Path(source or 'frozen/'+key+'.state')
 start=struct.unpack_from('<q',src.read_bytes())[0]
 stem='trials/'+label+'_'+key+'_'+str(time.time_ns())
 Path('trials').mkdir(exist_ok=True)
 args=[str(exe.resolve()),stem,'=7','7123','1e9',str(start+length),str(N),'1',str(src)]
 t=time.perf_counter()
 with open(stem+'.err','xb') as f:
  p=sp.Popen(args,stderr=f,stdout=sp.DEVNULL,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
  code=p.wait()
  times=[ctypes.c_ulonglong() for _ in range(4)]
  assert ctypes.windll.kernel32.GetProcessTimes(ctypes.c_void_p(int(p._handle)),*[ctypes.byref(v) for v in times])
 elapsed=time.perf_counter()-t;cpu=sum(v.value for v in times[2:])/1e7
 log=Path(stem+'.err').read_text()
 if code:raise RuntimeError((code,stem,log))
 if 'cone' in log:print('\n'.join(sorted(log.splitlines()[:-1],reverse=True)[:17]))
 r=dict(label=label,key=key,length=length,start=start,cpu=cpu,wall=elapsed,stem=stem,source=str(src),exe=str(exe))
 with open('events.jsonl','a') as f:f.write(json.dumps(r)+'\n')
 print(label,key,start,length,'CPU %.3f wall %.3f'%(cpu,elapsed),flush=True)
 return r
if __name__=='__main__':
 for i in ['LL','KK','DD']:os.environ.pop(i,None)
 if sys.argv[1]=='profile':
  snapshot();build(sys.argv[2],'p0',10,True)
  run('p0','even4096x10',30)
