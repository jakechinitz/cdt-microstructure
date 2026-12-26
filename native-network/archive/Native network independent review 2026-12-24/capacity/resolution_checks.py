"""Exact local counterexample. Check factorization under adjoining an independent bit.
A separate symmetry and incidence cross-check uses the actual marked face maps.
"""
from resolution_graph import *
from fractions import Fraction as Q
from collections import defaultdict
from math import log2,sqrt
from scipy.sparse import csr_matrix,eye
def diamond():
    t=seed()
    D0,D1,D2,D12=[completions([t[k] for k in s]) for s in [[0],[0,1],[0,5],[0,1,5]]]
    assert D1*13==D2*16
    print('diamond d(S),d(T1),d(T2),d(U)',D0,D1,D2,D12)
    # F = d(child)/(20 * 2^20 * D), one number per oriented edge
    # Change flows in BOTH directions of an undirected edge together.
    a,b,c=map(Q,[D1,D2,D12])
    eps=c*(a-b)/(a+b+2*c)
    r=[a,b,c,c];s=[a-eps,b+eps,c+eps,c-eps]
    assert all(x>0 for x in s)
    for i,j in [(0,1),(0,2),(1,3),(2,3)]:assert r[i]+r[j]==s[i]+s[j]
    assert s[0]*s[3]==s[1]*s[2]
    gain=2*sum(float(x)*log2(float(x/y)) for x,y in zip(r,s))
    assert gain>0
    print('cross ratio',Q(a,b),'positive epsilon (flow units)',eps,'entropy derivative sign',2*log2(a/b),'bits gained in rescaled units',gain)
    print('one-link monotone P two channels',Q(D1,19*D0),Q(D2,19*D0),'equal order path product',Q(D12,19*18*D0))
    print('overlap of two positive one-step columns via U',sqrt(D12**2/(D1*D2))/18)
def spectator(z):
    i,j,a,b,d,u,k=[z[x] for x in 'i j a b d mult k'.split()]
    n=len(k)
    A=csr_matrix((np.sqrt(a*b),(i,j)),shape=(n,n));A=A+A.T
    p=u/2.**20
    # In the product with bit 0,1 symmetry gives the same scaling for both copies,
    # after multiplying each by sqrt(2). Its equation is for A+I.
    def scale(G):
        y=np.sqrt(p/(G@np.ones(n)))
        for _ in range(3000):
            err=y*(G@y)/p
            if max(abs(err-1))<2.e-13:break
            y/=np.sqrt(err)
        assert max(abs(err-1))<2.e-13
        return y
    g=scale(A);w=scale(A+eye(n))
    ratio=(21/20)*(w[i]*w[j])/(g[i]*g[j])
    b=21*w**2/p
    print('spectator microscopic strength/g min max, empty, full',min(b),max(b),b[0],b[-1])
    print('spectator strength/g when k=2, dependent on geometry at fixed depth',b[k==2])
    print('system amplitude ratio with spectator vs bare min max',min(ratio),max(ratio))
    assert np.ptp(b[k==2])>.0001
    assert not np.allclose(ratio,1)
    print('fixed outgoing budget ratio to original with spectator empty/full at k=10',sqrt((21/11)/(20/10)),sqrt((21/10)/(20/10)))
    # Positive rule on product: d_joint(S,b)=d(S), so original entries and bit amplitude unchanged.
    # Maximum entropy conditional on the up/down mass at each state
    f=p[j]*z['b']/20
    assert np.allclose(np.bincount(i,weights=f,minlength=n)/p,(20-k)/20)
    assert np.allclose(np.bincount(j,weights=f,minlength=n)/p,k/20)
def count_ways(z):
    # For any template mask, count extensions by injective assignments of colours,
    # without using the propagation algorithm. For template edges their assignments
    # are already aligned. Each component can permute colours by an even permutation.
    # Unlabelled local frames allow four parity/orientation cosets in the stabilizer.
    # Count the labelled orbit size via stabilizers of each connected component.
    from math import factorial,prod
    from itertools import permutations
    from functools import lru_cache
    @lru_cache(None)
    def signature(comp):
        if not comp:return []
        pts=tuple({i for k in comp for i in E[k]})
        signs=[]
        for flip in [0,1]:
            for odd in [0,1]:
                vals=[]
                for q in permutations(range(5)):
                    if parity(q)!=odd:continue
                    vals.append(tuple(sorted((q[b],q[a]) if flip else (q[a],q[b]) for a,b in (E[k] for k in comp))))
                signs.append((min(vals),vals.count(min(vals))))
        return signs
    def check(index):
        mask=int(z['mask'][index]);edges=list(bits(mask));parts=[];free=set(range(10))
        while free:
            v=free.pop();todo=[v];used=set()
            for v in todo:
                for e in edges:
                    a,b=E[e];b+=5
                    if v in (a,b):
                        used.add(e)
                        if a in free:free.remove(a);todo.append(a)
                        if b in free:free.remove(b);todo.append(b)
            parts.append(signature(tuple(sorted(used))) if used else [((int((v>=5)^flip),),12) for flip in (0,0,1,1)])
        c=Counter(sig[0][0] for sig in parts)
        num=prod(factorial(m) for m in c.values())*prod(sig[0][1] for sig in parts)
        num*=sum(Counter(sig[t][0] for sig in parts)==c for t in range(4))
        size=Q(factorial(5)**2*12**10*4,num)
        assert size==Q(D*int(z['mult'][index]),int(z['d'][index]))
    for i in range(len(z['k'])):check(i)
    print('independent orbit-stabilizer check of all',len(z['k']),'class sizes passed')
if __name__=='__main__':
    diamond()
    with np.load(Path(__file__).with_name('resolution_graph.npz')) as z:
        spectator(z)
        count_ways({k:z[k] for k in z.files})
