from gap import *
import numpy as np,scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply
def web2(order,has):
    G=nx.DiGraph();box=list(itertools.product(range(-1,6),repeat=3));pile={c:[u for u in order if has(u,c)] for c in box}
    for c in box:
        seq=[('n',c)]+[('x',c,u) for u in pile[c]]+[('f',c)]
        for p,q in zip(seq,seq[1:]): G.add_edge(p,q,k=0)
        for g in range(3):
            d=list(c);d[g]+=1;d=tuple(d)
            if d not in pile: continue
            G.add_edge(('n',c),('n',d),k=g+1);G.add_edge(('f',c),('f',d),k=g+1)
            for u in pile[c]:
                if u in pile[d]: G.add_edge(('x',c,u),('x',d,u),k=g+1)
    for v in G: G.nodes[v]['fix']=v if v[0]!='x' else 'x'
    return G
th={cell(s) for s in range(12)}
has=lambda u,c: (max(c)-min(c)<=2 and 0<=sum(c)<=11) if u=='A' else (c in th and 4<=sum(c)<=11)
X,Y=web2('BA',has),web2('AB',has);print('e. wide: whole webs same',same(X,Y),'| presents same',same(after(X,6),after(Y,6)))
# f
def words(N):
    W=[w for n in range(N+1) for w in itertools.product('ab',repeat=n)];ix={w:i for i,w in enumerate(W)};M=collections.Counter()
    for w in W:
        if len(w)==N: continue
        for p in range(len(w)+1):
            for a in 'ab': M[ix[w],ix[w[:p]+(a,)+w[p:]]]+=1
    I,J=np.array(list(M)).T;v=np.array(list(M.values()),float);n=np.array([len(w) for w in W],float)
    return n,sp.csr_matrix((v,(I,J)),shape=(len(W),)*2)
ts=np.linspace(0,1,6);g=.7
for N in (12,14):
    n,M=words(N)
    for nm,A in (('every insertion a history',M),('one per result',(M>0).astype(float))):
        x=np.zeros(len(n),complex);x[0]=1;S=expm_multiply(1j*g*(A+A.T).tocsc(),x,start=0,stop=1,num=6,endpoint=True);p=abs(S)**2
        print('f. cutoff %d %s: mean'%(N,nm),np.round(p@n,3),'total %.0e'%abs(p.sum(1)-1).max())
print('   formula sinh^2          :',np.round(np.sinh(np.sqrt(2)*g*ts)**2,3))
