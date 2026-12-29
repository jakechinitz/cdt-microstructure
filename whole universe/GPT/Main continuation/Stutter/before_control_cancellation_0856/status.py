from pathlib import Path
import json,os
os.chdir(Path(__file__).resolve().parent)
def row(d,n):
 p=sorted((d/'verified').glob(n+'_*.json'))
 if p:
  r=json.loads(p[-1].read_text());s=r.get('completed',r['sweep'])
 else:s=0
 print('%-16s  %6d/100000 verified sweeps'%(n,s))
 return s
b=Path('..')
print('10 intervals')
now=[row(b,n) for n in ('even2048','hump2048')]
print('Next group' if min(now)<100000 else 'Second group')
for n in ('even4096','hump4096'):row(b,n)
c=[row(Path('.'),n) for n in ('stress','reference')]
print('20 intervals', 'waiting on controls' if min(c)<100000 else 'released unless paused')
for n in ('even4096','hump4096'):row(b/'Twenty',n)
f=sorted(Path('readings').glob('summary_*.json'),key=lambda p:p.stat().st_mtime_ns)
if f:
 print('Last two thirds so far. A full chain has 500 frames. Partial thirds move.')
 print('name             frames       T     SE    amplitude   rank    T thirds')
 for n,r in json.loads(f[-1].read_text()).items():
  if n=='contrast_SE':
   print('stress vs reference, estimated combined errors',r); continue
  z=r['retained'];print('%-16s %4d   %+.3f  %.3f     %.3f    %.3f  '%(n,r['frames'],z['T'][0],z['T'][1],z['amplitude'][0],z['rank'][0]),' '.join('%+.3f'%r[t]['T'][0] for t in ('first','middle','last')))
for folder in [Path('.'),b,b/'Twenty']:
 for f in folder.glob('*.err'):
  if f.stat().st_size:print(f,f.read_text()[-400:])
