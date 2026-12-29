from lab import *
def verify_files(a,b):
 assert (a['source'],a['length'],a['start'])==(b['source'],b['length'],b['start'])
 for ext in ['state','vol','csv','len','geom','bin']:
  suffix=('.state' if ext=='state' else '_%07d.'%a['start']+ext)
  x,y=[Path(r['stem']+suffix).read_bytes() for r in (a,b)]
  if ext=='state':
   assert len(x)==len(y) and len(x)>720000
   x=x[:144]+x[152:];y=y[:144]+y[152:]
  if x!=y:
   at=next((i for i,(v,w) in enumerate(zip(x,y)) if v!=w),min(len(x),len(y)))
   raise AssertionError((a['key'],ext,at,x[at:at+40],y[at:at+40]))
def verify(a,b):
 verify_files(a,b)
 print('Verified',a['key'],a['length'],'speed CPU %.3f elapsed %.3f'%(a['cpu']/b['cpu'],a['wall']/b['wall']),flush=True)
def past(label,key,length):
 return [a for a in map(json.loads,Path('events.jsonl').read_text().splitlines()) if a['label']==label and a['key']==key and a['length']==length][-1]
def compare(label,key,length,base='live',flip=False):
 args=[(base,True),(label,False)]
 a,b=[run(l,key,length,o) for l,o in args[::(-1 if flip else 1)]]
 if flip:a,b=b,a
 verify(a,b)
 return a,b
