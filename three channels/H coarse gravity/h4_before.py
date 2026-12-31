"""Read A5c directly before the lower Delta interval, on the same retrospectively selected layers."""
import h4_origin as h
from point_union import d
import numpy as np,json,hashlib,inspect
raw=(h.root/'large_volume_2026-12-08/inputs/A5c_sweep500000.json').read_bytes()
g=json.loads(raw)
a=np.array([[int(x),t] for x,t in g['vtime'].items()])
v=d.remap(a[:,0],np.array(list(g['pent'].values()),np.int64))
assert g['K']==80
n41=int(np.sum(np.isin((a[:,1][v]==a[:,1][v[:,0],None]).sum(1),[1,4])))
src=inspect.getsource(h.measure)
body=src[src.index('    times='):]
code='def start(a,v,rec,name,t):\n'+body
exec(code,h.__dict__)
r=h.start(a,v,dict(N41=n41),'A5c',500000)
r['sha']=hashlib.sha256(raw).hexdigest()
print(r['N41'],r['contrast'])
with open('h4_before.json','x') as f:json.dump(r,f)
