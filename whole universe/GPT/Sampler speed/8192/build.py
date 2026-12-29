"""Build larger versions of the immutable reference and tested accelerators."""
from pathlib import Path
import os,sys,hashlib,subprocess as sp,json
here=Path(__file__).resolve().parent
parent=here.parent
FRAME=12288
OLD=6000
OFFSET=152+8+30000*4
def size(k,cap=FRAME):return OFFSET+100*cap+4*k+104
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def save(p,b):
 p=Path(p);p.parent.mkdir(exist_ok=True,parents=True)
 if p.exists():assert p.read_bytes()==b,p
 else:
  with p.open('xb') as f:f.write(b)
def widen(p,k,fast):
 s=p.read_text()
 def rep(a,b):
  nonlocal s
  assert s.count(a)==1,(p,a)
  s=s.replace(a,b)
 if p.name=='scan_kernel.h':
  if fast:
   rep('#define HB 18','#define HB 19')
   rep('assert(N4<10000);','')
  rep('#define MV 30000','''#define MV 30000
#define FRAME_CAP %d
#define TRI_BITS 18
#define TRI_SLOTS (1U<<TRI_BITS)'''%FRAME)
  rep('static int C[MC][5]', '''_Static_assert(25ULL*FRAME_CAP < (1ULL<<HB),"face table cannot fill");
_Static_assert(10ULL*FRAME_CAP < TRI_SLOTS,"triangle table cannot fill");
_Static_assert(FRAME_CAP<MC && MV<32768 && sizeof(short)==2,"index storage");
static int C[MC][5]''')
  rep('static void addc(const int*v){int c=','static void addc(const int*v){assert(N4<FRAME_CAP && nfre>0);int c=')
  rep('static void seed(int nt,int p){int n=0;', '''static void seed(int nt,int p){
 assert(p>=0 && p<=63 && nt>0 && nt<=20 && 4LL*nt*(p?p*p:5)<=FRAME_CAP);
 int n=0;''')
 if p.name=='correct.h':
  rep('keys[65536]','keys[TRI_SLOTS]')
  rep('used[65536]','used[TRI_SLOTS]')
  rep('assert(n<=6000);','assert(n>=0 && n<=FRAME_CAP);')
  rep('ULL)>>48;', 'ULL)>>(64-TRI_BITS);')
  rep('(h+1)&65535;', '(h+1)&(TRI_SLOTS-1);')
 if p.name=='exchange.h':
  rep('MAXFRAME=6000','MAXFRAME=FRAME_CAP')
  rep('static void loadR(const Web*w){','''static void loadR(const Web*w){
 assert(w->n>0 && w->n<=MV && w->m>0 && w->m<=MAXFRAME);
 for(int t=0;t<w->m;t++)for(int j=0;j<5;j++)assert((unsigned)w->a[t][j]<MV);''')
 if p.name=='moveK.h':rep('old[6000]','old[MAXFRAME]')
 if p.name=='longrun_k.h':
  rep('sizeof(Web)=='+str(size(k,OLD)-152),'sizeof(Web)=='+str(size(k)-152))
  rep('fread(&webS,sizeof webS,1,f)==1','fread(&webS,sizeof webS,1,f)==1 && fgetc(f)==EOF && !ferror(f)')
  rep('EPS=.02;','EPS=.02;assert(TG==2048||TG==4096||TG==8192);')
  if k==20:
   rep('(p==7 || p==0)','(p==7 || p==0 || (p==10 && TG==8192))')
   rep('N4==3920 &&','N4==4*BINS*p*p &&')
  else:
   rep('if(hd.sweep%100==0){measure2','if(hd.sweep%100==0){if(mixed)checkLabels();measure2')
 return s.encode()
def build(zig,k,kind):
 assert k in (10,20) and kind in ('ref','fast')
 sub=kind+str(k);out=here/sub
 src=parent/sub
 files={}
 for folder in ('Contact bridge','Local time trades','Volume transfer'):
  for f in (src/folder).iterdir():
   if f.suffix in ('.c','.h'):
    new=out/folder/f.name
    save(new,widen(f,k,kind=='fast'))
    files[str(new.relative_to(out))]=[sha(f),sha(new)]
 save(here/'angle.dat',(parent/'angle.dat').read_bytes())
 exe=out/'native.exe'
 if not exe.exists():
  sp.run([zig,'cc','-O3','-march=native','Volume transfer/longk.c','-o','native.exe'],cwd=out,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW,check=True)
 save(out/'manifest.json',json.dumps(dict(k=k,kind=kind,exe=sha(exe),files=files),indent=1).encode())
 print('Built',sub,sha(exe)[:12],size(k),flush=True)
if __name__=='__main__':
 for k in (20,10):
  for kind in ('fast','ref'):build(sys.argv[1],k,kind)
