"""Read-only exact replay of two already completed production blocks."""
from fast import *
from concurrent.futures import ThreadPoolExecutor
import time,psutil
assert __debug__
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
run=Path('C:/cdt_phase_test/ordinary3_Grown32k01')
d=run/'settle';a=d/'block_00030000';b=d/'block_00031000'
opening=read(a/'verified.json');ending=read(b/'verified.json')
f=[]
with (d/'profiles.jsonl').open() as fp:
 for line in fp:
    x=json.loads(line)
    if x['sweeps']>31000:break
    if x['sweeps']>30000:f.append(x)
assert len(f)==250 and len({x['k4'] for x in f})==1
def data(path,i):
 t=read(path/'verified.json')['items'][i];dest=path/t['file']
 assert sha(dest)==t['sha256']
 with np.load(dest,allow_pickle=False) as a:return tuple(a[k] for k in 'hvp')
def lane(i):
 g=Fast(data(a,i))
 stream=opening['streams'][i];seed=read(run/'design.json')['streams'][i]
 tic=time.perf_counter()
 for j,row in enumerate(f,1):
    cp=(2.20205311516,.326138328034,row['k4'],.001,32000.)
    stats=np.zeros((7,3),'i8')
    for q in row['counts']:
        stream,h=g.step(cp,56320,seed,stream)
        assert list(g.counts()[5:])==q[i],(i,j,'counts')
        stats+=h
    assert stats.tolist()==row['stats'][i],(i,j,'stats')
    assert all(row['slots'][i][k]==v for k,v in g.info().items()),(i,j,'features')
    if j%50==0: print(json.dumps(dict(web=i+1,sweeps=j*4,seconds=time.perf_counter()-tic)),flush=True)
 g.audit()
 assert stream==ending['streams'][i]
 assert all(np.array_equal(u,v) for u,v in zip(data(b,i),g.pack()))
 print(json.dumps(dict(web=i+1,matched=56320000,full_audit=True,rng=True,packed_arrays=True)),flush=True)
with ThreadPoolExecutor(2) as pool:list(pool.map(lane,[0,1]))
