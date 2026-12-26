from pathlib import Path
import sys,itertools,json,time
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'Local split'))
from links import *
from scipy.sparse.csgraph import shortest_path
from collections import Counter
def result(tag):
    p=home/datetime.now().strftime(tag+'_%Y%m%d_%H%M%S_%f')
    p.mkdir();print(p.name,flush=True);return p
def blocks(code):
    interior=common.copy()
    for k in range(6):
        if not(code>>k&1):interior+=caps[k//2][k%2]
    ed=np.array(interior)
    adj=csr_matrix((np.ones(len(ed)),(ed[:,0]+27,ed[:,2])),shape=(54,54))
    return adj+adj.T
def audit():
    stats=[]
    for i in range(64):
        mat=blocks(i)
        d=shortest_path(mat,directed=False,indices=[0,27]).min(0)
        stats.append(dict(mask=i,components=int(connected_components(mat,directed=False,return_labels=False)),
                          unreachable=np.nonzero(~np.isfinite(d))[0].tolist(),depth=int(max(d[np.isfinite(d)]))))
    return stats
def fronts(n,seed,rule):
    rng=np.random.default_rng(seed)
    u=rng.random((n,)*3)
    m=u<1/27
    if rule=='periodic':m=np.count_nonzero(np.indices(u.shape)%3,axis=0)==0
    for r,a in enumerate([.35,.53,.75,1.03]):
        if rule=='threshold':m=.34+u*(1.03-.34)<=a
        elif r:m=np.logical_or.reduce([m]+[np.roll(m,d,i) for d in [-1,1] for i in range(3)])
        yield m
def codes(m):
    return sum(np.roll(m,(-1,1)[j],i).astype(np.int16)<<(2*i+j) for i in range(3) for j in range(2))
if __name__=='__main__':
    out=result('patterns')
    s=audit()
    save(out/'masks.json',s);print(Counter(x['components'] for x in s),max(x['depth'] for x in s))
    for rule in ['periodic','seed','threshold']:
        for m in fronts(9,931,rule):
            g=Mesh(m);g.check()
            print(rule,m.sum(),len(set(codes(m)[m])),sum(len(s[i]['unreachable']) for i in codes(m)[m]))
