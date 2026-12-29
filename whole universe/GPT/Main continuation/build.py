from pathlib import Path
import tarfile, sys, subprocess, hashlib
root=Path('../../Free webs 2026-12-26/Whole universe')
src=root/'Bigger webs'
def install(f,data):
 p=Path(f)
 p.parent.mkdir(parents=True,exist_ok=True)
 if p.exists():
  assert p.read_bytes()==data, p
 else:
  with p.open('xb') as out: out.write(data)
def windows(s):
 def rep(a,b):
  nonlocal s
  assert s.count(a)==1,a
  s=s.replace(a,b)
 rep('struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;', 'return (double)clock()/CLOCKS_PER_SEC;')
 rep('char a[300],b[300];sprintf(a,"%s.state.new",name);sprintf(b,"%s.state",name);','char a[300];sprintf(a,"%s.state",name);')
 rep('assert(!rename(a,b));','')
 rep('assert(argc==8);','_Static_assert(sizeof(Head)==152 && sizeof(Web)==720152,"checkpoint");assert(argc==9);assert(!getenv("KK")&&!getenv("LL")&&!getenv("DD"));')
 rep('sprintf(fn,"%s.state",name);FILE*f=fopen(fn,"rb");','FILE*f=fopen(argv[8],"rb");assert(f||!strcmp(argv[8],"-"));')
 rep('total=countpart(NULL,N4,1);memcpy(s_', 'total=countpart(NULL,N4,1);assert(!memcmp(&total,&webS.geom,sizeof total));memcpy(s_')
 rep('report_measure((int)hd.sweep);','report_measure((int)hd.sweep);fflush(vol);fflush(diag);')
 return s
if __name__=='__main__':
 with tarfile.open(src/'code.tar.gz') as fresh,tarfile.open(root/'Long mixed run/source.tar.gz') as base:
  for d,names in [('Contact bridge','scan_kernel.h correct.h audit.h bridge.h'),('Local time trades','checked_meas.h fixed_guard.h'),('Volume transfer','longk.c moveK.h longrun_k.h exchange.h angle.dat batch.h length.h start.h spatial.h')]:
   for name in names.split():
    f=d+'/'+name
    b=(fresh.extractfile(f) if f in fresh.getnames() else base.extractfile('Boundary growth 2026-12-25/'+f)).read()
    if name=='longrun_k.h':
     install('original/'+name,b)
     b=windows(b.decode()).encode()
    install(f,b)
    if name=='angle.dat':install(name,b)
 install('width2.py',(src/'width2.py').read_bytes())
 assert not Path('main.exe').exists()
 subprocess.run([sys.argv[1],'cc','-O3','-march=native','Volume transfer/longk.c','-o','main.exe'],check=True)
