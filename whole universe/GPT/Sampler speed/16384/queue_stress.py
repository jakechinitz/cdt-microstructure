"""Four 16k lanes with two deliberately staggered initial conditions. Same engine and lock."""
import sys,json
import queue_large as q
seeds=q.here/'stress_starts'/'seeds.json'
digest='a862da2c71a6347d4f3ea1e7f562d2d3d8bec0ccec6bcbc0b7e55fdd84da10a5'
original_preflight=q.preflight
lanes=q.lanes=[(k,s) for k in (20,30) for s in ('even','stutter')]
def setup(k,s):
 assert (k,s) in lanes and q.sha(seeds)==digest
 name=s+str(k)
 spec=json.loads(seeds.read_text())[name]
 path=seeds.parent/name/'wide.state'
 assert q.sha(path)==spec['sha'] and q.engine(k)=='wide'
 t,n,m,b=q.decode(path.read_bytes(),k)
 assert t==0 and m==spec['pieces'] and n==spec['points'] and list(b)==spec['volumes']
 return path,spec['seed'],q.root/name
def preflight():
 assert len(set(lanes))==4 and len(lanes)==4 and q.budget==100000
 assert not any(p for p in q.root.glob('*/block_*.json') if p.parent.name not in {s+str(k) for k,s in lanes})
 original_preflight()
 q.log('Verified sweep-zero starts',lanes,'100000 sweeps per lane')
q.setup=setup
q.preflight=preflight
restore,base_main,status=q.restore,q.base_main,q.status
if __name__=='__main__':
 if sys.argv[1:]==['start']:q.main()
 elif sys.argv[1:]==['status']:status()
 elif sys.argv[1:]==['check']:preflight();status()
 else:raise SystemExit('use status, check or start')
