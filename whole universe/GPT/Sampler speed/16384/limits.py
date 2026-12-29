"""Read existing logs. Estimate how often large vertex orders could affect proposals."""
from pathlib import Path
import csv,struct
from array import array
from collections import Counter
def exposure(folder):
 folder=Path(folder)
 peaks={int(r[0]):int(r[4]) for r in csv.reader(next(folder.glob('next_*.vol')).read_text().splitlines())}
 assert peaks
 out=dict(samples=len(peaks),max_peak=max(peaks.values()),at_limit=sum(n>=1024 for n in peaks.values()),
          over_limit=sum(n>1024 for n in peaks.values()),frames=0,oversize_slots=0,slots=0,largest_count=0)
 with next(folder.glob('next_*.bin')).open('rb') as f:
  while header:=f.read(8):
   sw,n=struct.unpack('<ii',header)
   a=array('h');a.fromfile(f,15*n)
   counts=Counter()
   for j in range(5):counts.update(a[j::15])
   assert sum(counts.values())==5*n and max(counts.values())==peaks[sw]
   out['frames']+=1
   big=[v for v in counts.values() if v>1024]
   out['oversize_slots']+=sum(big)
   out['slots']+=5*n
   out['largest_count']=max(out['largest_count'],len(big))
 return out
def aggregate(rows):
 rows=list(rows)
 if not rows:return {}
 return {key:(max if key in ('max_peak','largest_count') else sum)(row[key] for row in rows) for key in rows[0]}
if __name__=='__main__':
 import json
 from build import here
 for folder in sorted((here/'production').glob('*[0-9]')):
  measurements=aggregate(json.loads(p.read_text())['orders'] for p in sorted(folder.glob('block_*.json')))
  print(folder.name,measurements)
