"""Supplemental checks chosen after primary results. No geometry evolution."""
import measure as m
import itertools
import numpy as np
import json
job=m.limit()
def positive():
    # Six periodic coordinates. Each vertex carries a direction label in K3,3.
    # Move +/- on the corresponding axis or change direction to one of 3 neighbours.
    shape=(6,6,7,7,7,7)
    n=int(np.prod(shape))
    ix=np.arange(n,dtype='i4').reshape(shape)
    g=np.empty((n,6,5),'i4')
    for j in range(6):
        for i,offset in enumerate((-1,1)):g[:,j,i]=6*np.roll(ix,offset,axis=j).ravel()+j
        g[:,j,2:]=6*ix.reshape(-1,1)+np.arange(3)+(3 if j<3 else 0)
    z,_=m.measure(g.reshape(-1,5));del g
    spec=np.zeros(len(m.T))
    sym=np.zeros((6,6));sym[:3,3:]=sym[3:,:3]=1
    freq=[2*np.cos(2*np.pi*np.arange(l)/l) for l in shape]
    for q in freq[0]:
        vals=np.array([[q,*x] for x in itertools.product(*freq[1:])])
        mat=np.broadcast_to(sym,(len(vals),6,6)).copy()
        mat[:,np.arange(6),np.arange(6)]=vals
        lam=np.abs(np.linalg.eigvalsh(mat/5))
        spec+=[float(np.sum(lam**int(k))) for k in 2*m.T]
    return dict(n=6*n,exact=m.dim(spec/(6*n)).tolist(),estimate=m.dim(z.mean(1)).tolist())
if __name__=='__main__':
    m.gate()
    control=positive()
    print('positive',control['n'],max(control['exact']),max(control['estimate']),m.mem(),flush=True)
    with open('positive.json','x') as f:json.dump(control,f,indent=2)
    with open('additional.jsonl','x') as f:
        for t in (410000,470000,530000,590000):
            for j,name in enumerate(('H1','H2','H3','H4')):
                m.gate()
                g,row=m.read_h(name,t)
                seed=100*t+10*j+17
                z,floor=m.measure(g,seed)
                del g
                row.update(times=(2*m.T).tolist(),P=z.tolist(),floor=floor.tolist(),mem=m.mem(),seed=seed)
                print(json.dumps(row),file=f,flush=True)
                print(name,t,m.mem(),flush=True)
