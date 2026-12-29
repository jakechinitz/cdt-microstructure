"""Read only. Never add unfinished batches to the scientific sample."""
from manage import *
for n,base in offset.items():
 rec=record(n)
 done=rec['completed'] if rec else (state('seeds/'+n+'.state')['sweep']-base if n.endswith('2048') else 0)
 live=done
 files=sorted(Path('work').glob(n+'_*.vol'))
 if files:
  r=rows(files[-1])
  for row in reversed(r):
   if len(row)==15:
    live=max(live,int(row[0])-base)
    break
 recent=[json.loads(f.read_text()) for f in sorted(Path('verified').glob(n+'_*.json'))[-6:]]
 rate=sum(u['seconds'] for u in recent)/max(1,sum(u['sweep']-u['begin'] for u in recent))
 print(f"{n:<9} verified {done:>6,}/{limit:,}   last reported {live:>6,}   "+(f"{rate:.3f} sec/sweep, ~{(limit-live)*rate/60:.0f} min remaining" if rate else 'no timing yet'))
for f in sorted(Path('.').glob('controller_*.err')):
 if f.stat().st_size:print(f,f.read_text()[-450:])
