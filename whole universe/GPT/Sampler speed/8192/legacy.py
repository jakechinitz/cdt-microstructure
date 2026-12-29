"""Replay two archived 4096 trials in enlarged fast builds, checking against old production binaries."""
from build import here,parent,sha
from run import run,expand,check
import json,time,sys
def replay(folder,k):
 records=[json.loads(x) for x in (parent/'events.jsonl').read_text().splitlines()]
 z,=[r for r in records if r['key']=='even4096x%d'%k and r['label']=='live' and r['length']==100]
 p=folder/('replay%d'%k)
 source=parent/z['source']
 if not (p/'verified.json').exists():
  run(p,k,100,source=source,target=4096,kind='fast')
 meta=json.loads((p/'verified.json').read_text())
 assert meta['input_hash']==sha(source) and meta['output_hash']==sha(p/'next.state')
 start=z['start']
 check(p,k,start,start+100,4096)
 stem=parent/z['stem']
 for ext in ['bin','len','csv','geom','vol']:
  tail='_%07d.'%start+ext
  assert (p/('next'+tail)).read_bytes()==stem.with_name(stem.name+tail).read_bytes(),ext
 a=expand(stem.with_suffix('.state').read_bytes(),k)
 b=(p/'next.state').read_bytes()
 assert a[:144]+a[152:]==b[:144]+b[152:],'state'
 print('LEGACY MATCH',k,'layers',start,'to',start+100,flush=True)
if __name__=='__main__':
 if not __debug__:raise RuntimeError('assertions required')
 folder=here/'tests'/('legacy_'+str(time.time_ns()) if len(sys.argv)==1 else sys.argv[1])
 print(folder,flush=True)
 for k in [10,20]:replay(folder,k)
