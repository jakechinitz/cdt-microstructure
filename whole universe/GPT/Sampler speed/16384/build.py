"""Widen the qualified D and independent reference sources without changing local rules."""
from pathlib import Path
import os,sys,hashlib,subprocess as sp,json
here=Path(__file__).resolve().parent
parent=here.parent
prev=parent/'8192'
FRAME,OLD=24576,12288
OFFSET=152+8+30000*4
def size(k,cap=FRAME):return OFFSET+100*cap+4*k+104
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def save(p,b):
 p=Path(p);p.parent.mkdir(exist_ok=True,parents=True)
 if p.exists():assert p.read_bytes()==b,p
 else:
  with p.open('xb') as f:f.write(b)
def widen(f,k,kind):
 s=f.read_text()
 def rep(a,b):
  nonlocal s
  assert s.count(a)==1,(f,a)
  s=s.replace(a,b)
 if f.name=='scan_kernel.h':
  rep('#define FRAME_CAP 12288','#define FRAME_CAP 24576')
  rep('#define TRI_BITS 18','#define TRI_BITS 19')
  if kind=='fast':rep('#define HB 19','#define HB 20')
 if f.name=='longrun_k.h':
  rep('sizeof(Web)=='+str(size(k,OLD)-152),'sizeof(Web)=='+str(size(k)-152))
  rep('||TG==8192);','||TG==8192||TG==16384);')
  if k==20:rep('(p==10 && TG==8192)','(p==10 && TG==8192) || (p==14 && TG==16384)')
 return s.encode()
def build(k,kind):
 assert __debug__ and k in (10,20) and kind in ('fast','ref')
 out=here/(kind+str(k))
 if kind=='fast':
  source=prev/'lab'/('d'+str(k))
  manifest=json.loads((source/'hashes.json').read_text())
  assert manifest['exe']==json.loads((prev/'tests/checked/qualification.json').read_text())['binaries'][str(k)]
  inputs=manifest['sources']
 else:
  source=prev/('ref'+str(k))
  manifest=json.loads((source/'manifest.json').read_text())
  inputs={p:v[1] for p,v in manifest['files'].items()}
 assert sha(source/'native.exe')==manifest['exe']
 files={}
 for rel,digest in inputs.items():
  f=source/rel
  assert sha(f)==digest
  save(out/rel,widen(f,k,kind))
  files[rel]=[digest,sha(out/rel)]
 save(here/'angle.dat',(prev/'angle.dat').read_bytes())
 exe=out/'native.exe'
 if not exe.exists():
  zig=Path(os.environ['TEMP'])/'SolNativeCompiler_20261226/ziglang/zig.exe'
  sp.run([str(zig),'cc','-O3','-march=native','Volume transfer/longk.c','-o','native.exe'],cwd=out,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW,check=True)
 save(out/'manifest.json',json.dumps(dict(k=k,kind=kind,exe=sha(exe),files=files),indent=1).encode())
 print('Built',out.name,sha(exe)[:12],size(k),flush=True)
if __name__=='__main__':
 for k in (20,10):
  for kind in ('fast','ref'):build(k,kind)
