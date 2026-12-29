from pathlib import Path
import subprocess,sys
def install(f,b):
 p=Path(f);p.parent.mkdir(exist_ok=True,parents=True)
 if p.exists():assert p.read_bytes()==b
 else:
  with p.open('xb') as g:g.write(b)
for d in ['Contact bridge','Local time trades','Volume transfer']:
 for p in (Path('..')/d).iterdir():
  if p.suffix not in ['.c','.h']:continue
  b=p.read_bytes()
  if p.name=='longrun_k.h':
   b=b.replace(b'assert(!getenv("KK")&&!getenv("LL")&&!getenv("DD"));',b'assert(getenv("KK")&&getenv("LL")&&getenv("DD"));')
   b=b.replace(b'if(getenv("LL"))LAYER=1;',b'if(getenv("LL"))LAYER=1; assert(TG==2048 && LAYER==1 && !mixed && atof(getenv("KK"))==2.2 && (DEL==.15||DEL==.4));')
   b=b.replace(b'correcting=1;',b'assert(!nonlayer(total));correcting=1;')
  if p.name=='correct.h':
   assert b.count(b'static double weight[MV];')==1
   b=b.replace(b'static double weight[MV];',b'assert(!nonlayer(fresh)); z-=DEL*fresh.x[3]; static double weight[MV];')
  install(p.relative_to('..'),b)
install('angle.dat',Path('../angle.dat').read_bytes())
install('stutter.py',Path('../../../Free webs 2026-12-26/Whole universe/Stuttering check/stutter.py').read_bytes())
assert not Path('control.exe').exists()
subprocess.run([sys.argv[1],'cc','-O3','-march=native','Volume transfer/longk.c','-o','control.exe'],check=True)
