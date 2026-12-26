"""Compare graph-derived distances to withheld angles. No embedding enters the graph estimator."""
import numpy as np,csv
from bridge import counts
from collections import deque
from math import comb,pi
def bfs(m):
    _,faces=counts(m,17,True)
    vertices=set()
    for I,b in faces:
        for k in range(16):
            vertices.add(b+sum(1<<j for r,j in enumerate(I) if k>>r&1))
    assert len(vertices)==2*sum(comb(m-1,j) for j in range(5))
    for o in np.random.default_rng(171).choice(sorted(vertices),12):
        o=int(o);q=deque([o]);dist={o:0}
        while q:
            x=q.popleft()
            assert dist[x]==(o^x).bit_count()
            for i in range(m):
                y=x^(1<<i)
                if y in vertices and y not in dist:
                    dist[y]=dist[x]+1;q.append(y)
        assert len(dist)==len(vertices)
    return len(vertices)
if __name__=='__main__':
    print('BFS 12 sources',[(m,bfs(m)) for m in (6,10,16,20)])
    with open('distance.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('m pairs rms_fraction_diameter predicted p95 rms_cosine_error'.split())
        rng=np.random.default_rng(30091)
        N=8192
        x=rng.normal(size=(2*N,5));x/=np.linalg.norm(x,axis=1)[:,None]
        true=np.arccos((x[:N]*x[N:]).sum(1))/pi
        expected=np.mean(true*(1-true))
        errors=np.zeros(N)
        u=rng.normal(size=(4096,5))
        for end in range(16,4097,16):
            b=x@u[end-16:end].T>0
            errors+=np.count_nonzero(b[:N]!=b[N:],axis=1)
            if end&(end-1):continue
            dist=errors/end
            z=[end,N,np.sqrt(np.mean((dist-true)**2)),np.sqrt(expected/end),np.percentile(abs(dist-true),95),np.sqrt(np.mean((np.cos(pi*dist)-np.cos(pi*true))**2))]
            print(np.round(z,6),flush=True);w.writerow(z)
