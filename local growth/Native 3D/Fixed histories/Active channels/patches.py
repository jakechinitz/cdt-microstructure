"""Schedule complete exchanges. No dangling half exchanges at time boundaries."""
import sys,json
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from light_bridge import *
cert=json.loads((here.parent/'mixer_20261225_222432_676054.json').read_text())
perms=np.array(list(permutations(range(4))))
points=np.array(cert['base']+cert['rule']['alt'])
tiles=points[:,perms].transpose(1,0,2)
masks=cert['rule']['shellA']+cert['rule']['shellB']
picks=np.array([[j+5*((m>>j)&1) for j in V] for m in masks])
picks=np.take_along_axis(picks,points[picks].sum(-1).argsort(axis=1),axis=1)
assert np.all(np.diff(points[picks].sum(-1),axis=1)==1)
def rot(s,p):
    def edge(e):return tuple(tuple(np.array(x)[p]) for x in e)
    return dict(new=edge(s['new']),existing=edge(s['existing']),old_pair=list(map(edge,s['old_pair'])))
def flat(x,L):return (x[...,:3]%L)@np.array([L*L,L,1])
def label(x,t,L,T):
    return (x.sum(-1)+t)%T*L**3+flat(x,L)
def schedule(L,T,seed,attempt=1,periodic=False):
    assert L>=4 and T>=12
    rng=np.random.default_rng(seed)
    n=int(L**3*(T if periodic else T-5)*attempt)
    t=rng.integers(0,T,n) if periodic else rng.integers(1,T-4,n)
    xyz=rng.integers(0,L,(n,3))
    q=rng.integers(len(perms),size=n)
    # Random sequential acceptance. Only the 10 vertices used by each exchange.
    used=np.zeros(T*L**3,bool)
    keep=[]
    for i in range(0,n,10000):
        r=slice(i,i+10000)
        ids=(t[r,None]+points.sum(-1))%T*L**3+flat(tiles[q[r],:,:3]+xyz[r,None,:],L)
        for j,key in enumerate(ids):
            if not used[key].any():
                used[key]=True
                keep.append(i+j)
    assert used.sum()==10*len(keep)
    return t[keep],xyz[keep],q[keep]
def plan(L,T,data):
    t,xyz,q=data
    us=[];w=[];dx=[]
    for p in perms:
        for i,s in enumerate(cert['switches']):
            u,edges,info=mixer(rot(s,p))
            us.append((u-np.eye(3))/(1j-1))
            w.append([(*e[0][:3],axis(e)) for e in edges])
            assert tick(edges[0][0])==i and edges[1][0]==edges[2][0]
            dx.append((np.array(edges[0][0])-edges[1][0])@dirs)
    code=(3*q[:,None]+np.arange(3)).ravel()
    wires=np.array(w)[code]
    idx=4*flat(wires[:,:,:3]+np.repeat(xyz,3,axis=0)[:,None,:],L)+wires[:,:,3]
    tm=(t[:,None]+np.arange(3)).ravel()
    assert len(np.unique((tm[:,None]*4*L**3+idx).ravel()))==3*len(tm)
    s=tm.argsort()
    steps=np.searchsorted(tm[s],np.arange(T+1))
    return np.array(us),np.array(dx),[(idx[s[a:b]],code[s[a:b]]) for a,b in zip(steps,steps[1:])]
def outfolder(prefix):
    out=here/(prefix+'_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out.mkdir()
    return out
def writecsv(path,rows):
    with open(path,'x',newline='') as f:
        c=csv.DictWriter(f,fieldnames=list(rows[0]))
        c.writeheader();c.writerows(rows)
