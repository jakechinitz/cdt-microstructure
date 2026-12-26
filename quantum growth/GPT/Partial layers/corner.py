from multi import Web
import numpy as np,itertools,csv,collections
from cost2 import bend2
def audit(w,P):
    a,b=w.isok(P)
    arrows={(min(i,j),max(i,j)) for (i,f),j in w.out.items() if j is not None and (w.rad[i]<w.R-2. and w.rad[j]<w.R-1.3 or any(w.id[i][1]) or any(w.id[j][1]))}
    missing=arrows-{q for p in P for q in itertools.combinations(p,2)}
    faces=collections.Counter()
    inc=collections.Counter()
    z=np.array(P)
    orient=np.sign(np.linalg.det(w.X[z[:,1:]]-w.X[z[:,:1]]))
    for x,p in zip(orient,P):
        for j in range(5):
            q=p[:j]+p[j+1:]
            faces[q]+=int(x)*(-1)**j
            inc[q]+=1
    bad=sum(v>2 or v==2 and faces[q]!=0 or v==1 and any(any(w.id[i][1]) for i in q) for q,v in inc.items())
    return dict(pieces=len(P),bad_e=int((~a).sum()),bad_l=int((~b).sum()),bad_walls=bad,missing=len(missing),indeg=max(map(len,w.pv.values())),outdeg=max(map(len,w.nb)),cost=bend2(w,P,[(0,0,0)],0)[0] if a.all() else None)
def make(directions,R,missing=True):
    return Web([(f,[(0,0,0,0)]) for f in directions],R,missing)
if __name__=='__main__':
    with open('corner.csv','x',newline='') as f:
        for R in [3.4,4.]:
            for d in itertools.chain(itertools.combinations(range(4),2),[(0,1,2),(0,1,2,3)]):
                w=make(d,R)
                r=dict(R=R,d=''.join(map(str,d)),**audit(w,w.pieces()))
                if f.tell()==0:
                    writer=csv.DictWriter(f,fieldnames=r)
                    writer.writeheader()
                writer.writerow(r)
                f.flush()
                print(*r.values(),flush=True)
