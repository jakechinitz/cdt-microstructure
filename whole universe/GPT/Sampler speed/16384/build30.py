"""Period 30 copies. Leave all previous source and compiled files intact."""
from build import here,save,sha,size,Path,sp,os,json
def compile_tree(out,base,edit):
 info=json.loads((base/'manifest.json').read_text())
 files={}
 for name,hashes in info['files'].items():
  src=base/name;assert sha(src)==hashes[1]
  save(out/name,edit(src.name,src.read_text()).encode())
  files[name]=[sha(src),sha(out/name)]
 exe=out/'native.exe'
 if not exe.exists():
  zig=Path(os.environ['TEMP'])/'SolNativeCompiler_20261226/ziglang/zig.exe'
  sp.run([str(zig),'cc','-O3','-march=native','Volume transfer/longk.c','-o','native.exe'],cwd=out,check=True,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
 save(out/'manifest.json',json.dumps(dict(exe=sha(exe),source=base.name,files=files),indent=1).encode())
 print('built',out.name,sha(exe)[:12],flush=True)
def period(name,s):
 def rep(a,b):
  nonlocal s
  assert s.count(a)==1,a
  s=s.replace(a,b)
 if name=='scan_kernel.h':rep('nt<=20 &&','nt<=30 &&')
 if name=='exchange.h':rep('BINS=20','BINS=30')
 if name=='longrun_k.h':
  rep('sizeof(Web)=='+str(size(20)-152),'sizeof(Web)=='+str(size(30)-152))
  start=s.index(' assert(BINS==20')
  s=s[:start]+''' assert(BINS==30 && TG==16384 && (p==11||p==0));
 seed(BINS,p?p:5);
'''+s[s.index(' double a=phaseR',start):]
  rep('400-piece minimal product up to 1024','3000-piece product up to 8196')
  rep('N4==400','N4==3000')
  rep('j<104;','j<866;')
  rep('level=8+j%4','level=13+j%4')
  rep('N4==1024','N4==8196')
  rep('a>.50 && a<.65','a>.58 && a<.65')
 return s
if __name__=='__main__':
 for e in ('fast','ref'):compile_tree(here/(e+'30'),here/(e+'20'),period)
