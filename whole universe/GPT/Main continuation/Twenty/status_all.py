from manage20 import *
def show(root,n,base):
 records=sorted((root/'verified').glob(n+'_*.json'))
 done=json.loads(records[-1].read_text())['completed'] if records else 0
 f=sorted((root/'work').glob(n+'_*.vol'))
 last=done
 if f:
  for r in reversed(rows(f[-1])):
   if len(r)==(15 if root==Path('..') else 25):
    last=max(done,int(r[0])-base)
    break
 print(f'{n:<10} verified {done:>6,}/100,000    last reported {last:>6,}')
print('10 layers')
for n,base in [('even2048',0),('hump2048',100000),('even4096',0),('hump4096',100000)]:
 show(Path('..'),n,base)
print('20 layers,', 'released' if ready() else 'waiting on both 2048 runs')
for n in offset:show(Path('.'),n,0)
for folder in [Path('..'),Path('.')]:
 for f in folder.glob('controller*.err'):
  if f.stat().st_size:print(f,f.read_text()[-450:])
