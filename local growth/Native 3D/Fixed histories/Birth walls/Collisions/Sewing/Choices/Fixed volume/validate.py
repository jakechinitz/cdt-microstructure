"""Independent small walk sum and explicit seam volume cross-check."""
from ensemble import *
from sew import Sewn
from slices import profile
from exact import algebra
import math
def small(R,j,D=136):
    # explicit recursion over all event choices, append waits 1-by-1 by
    # iterating their individual durations. Prune only on time-to-return.
    L=34;V,A,C=tables(R,j)
    edges={v:[] for v in widths}
    for k,r in enumerate(R):
        for a,b in [(r['n'],r['m']),(r['m'],r['n'])]:
            edges[a].append((b,V[k],A[k],C[k]))
    ans=[]
    def go(v,left,vol,S,c,episodes):
        if v==4 and abs(vol+left*64-125*D)<=.001*125*D:
            ans.append((S,c,episodes))
        for u,d,a,h in edges[v]:
            rem=left-L-(L if u!=4 else 0)
            for t in range(rem+1):
                go(u,left-L-t,vol+t*v**3+d,S+a,c+h,episodes+int(v==4))
    go(4,D,0,0,0,0)
    T=info(R,j,D,125,.001)
    for k in ('count','action'):
        z,_=measure(T,j,D,125,.001,'both',k)
        p=np.array([a+c if k=='action' else c for a,c,e in ans])
        assert abs(z['logZ']-logsumexp(p))<1e-8
        assert abs(z['episodes']-np.exp(p-logsumexp(p))@[e for a,c,e in ans])<1e-8
    print('raw walks in band before symmetry weights',j,len(ans))
def explicit(R,j):
    b=Block(4,[o],40)
    d=(0,0,0,(71-2*b.origin)%5)
    s=Sewn(b,34,d)
    # A direct 68-layer excursion. Use explicit sum over all pieces, instead
    # of the reconstructed transition sections or the analytic wait formula.
    T=s.t
    k=lengths[j]
    c=Counter((T[f[0]],tuple(T[v]-T[f[0]] for v in f)) for f,p in s.P)
    V=math.fsum(n*shape(h,k)[2] for (_,h),n in c.items())/(24*shape(regs,k)[2])
    assert abs(V-2*R[0]['rules'][j]['V'])<1.e-7
    section=np.zeros(71)
    for (a,h),n in c.items():section[a:a+h[-1]]+=n*np.array(profile(h,k))
    # Complete only the outer regular tails. The internal join is measured from scratch.
    p=slices(R,j)[0];target=np.r_[p,p[-2::-1]]
    assert abs(section[3:-3]-target[2:-2]).max()<1e-8
    print('glued volume',j,V,'worst interior profile discrepancy',abs(section[3:-3]-target[2:-2]).max())
def testexact(R):
    # two distinct wait arrangements and two distinct 4 to 6 compositions
    # at exactly the same duration, volume and action.
    rows=[]
    for j in [0,1]:
        V,A,C=tables(R,j)
        for waits in [[91,0,61],[0,152,0]]:
            for pair in [[1,0,1],[0,2,0]]:
                counts=np.array(waits+[2,2]+[0]*5+pair)
                rows.append(dict(q=j,counts=counts.tolist(),D=int(counts[3:].sum()*34+sum(waits)),V4=float(np.dot(waits,[64,125,216])+counts[3:]@V),lnW=float(counts[3:]@A)))
        assert np.ptp([r['V4'] for r in rows[-4:]])<1e-8 and np.ptp([r['lnW'] for r in rows[-4:]])<1e-8
        print('matched',rows[-1])
    return rows
if __name__=='__main__':
    R=load()
    for j in (0,1):
        small(R,j)
        explicit(R,j)
    testexact(R)
