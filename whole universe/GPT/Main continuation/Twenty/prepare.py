from pathlib import Path
import subprocess,sys
parent=Path('..')
def install(name,b):
 p=Path(name)
 p.parent.mkdir(exist_ok=True,parents=True)
 if p.exists():assert p.read_bytes()==b,p
 else:
  with p.open('xb') as f:f.write(b)
for dirname in ('Volume transfer','Local time trades','Contact bridge'):
 for p in (parent/dirname).iterdir():
  if p.suffix not in ['.c','.h']:continue
  b=p.read_bytes()
  if p.name=='exchange.h':
   assert b.count(b'BINS=10')==1
   b=b.replace(b'BINS=10',b'BINS=20')
  if p.name=='longrun_k.h':
   assert b'seed(10,atoi(argv[2]+1))' in b
   b=b.replace(b'sizeof(Web)==720152',b'sizeof(Web)==720192').replace(b'seed(10,atoi(argv[2]+1))',b'new_seed(atoi(argv[2]+1))')
   b=b.replace(b'static Web webS;',Path('initial.h').read_bytes()+b'\nstatic Web webS;')
   b=b.replace(b'if(hd.sweep%100==0){measure2',b'if(hd.sweep%100==0){checkLabels();measure2')
  install(p.relative_to(parent),b)
install('angle.dat',(parent/'angle.dat').read_bytes())
s=(parent/'width2.py').read_text()
for a,b in [('k<10','k<len(v)'),('%10','%len(v)'),('min(s,10)','min(s,len(v))'),('r[:,5:15]','r[:,5:]')]:
 assert a in s
 s=s.replace(a,b)
install('width.py',s.encode())
assert not Path('twenty.exe').exists()
subprocess.run([sys.argv[1],'cc','-O3','-march=native','Volume transfer/longk.c','-o','twenty.exe'],check=True)
