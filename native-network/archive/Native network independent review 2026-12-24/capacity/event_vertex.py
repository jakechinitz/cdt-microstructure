"""Finite commuting kinetic completion on the six-switch sector. No calibration."""
from event_partition import *
import sympy as sp
from scipy.linalg import expm
def run():
    S,L=start();D=S[1];ms=L[1]
    def E(x):
        return {k:next((ms[j].after[k] for j in bits(x) if ms[j].after[k]!=D[k]),D[k]) for k in ports}
    # Shared labels, fixed across every branch
    g={k:k for k in ports[:40]}
    for m in ms:g[m.c[1]]=m.c[0]
    links=defaultdict(list)
    for k in g:
        for a in (k[0],D[k][0]):links[a].append(g[k])
    G=nx.Graph()
    for row in links.values():G.add_edges_from(combinations(row,2))
    color=nx.coloring.greedy_color(G,strategy='saturation_largest_first')
    print('colors',len(set(color.values())))
    assert max(color.values())<7
    labels={k:color[g[k]]-3 for k in g};labels.update({pair(D,k):labels[k] for k in g})
    print('labels',[[labels[k,r] for r in range(4)] for k in range(20)])
    assert all(len(set(labels[k,r] for r in range(4)))==4 for k in range(20))
    for x in [0]+[1<<i for i in range(12)]:
        Y=E(x);assert all(labels[k]==labels[pair(Y,k)] for k in labels)
    # Four-state isolated square
    def line(i,j):
        v=sp.eye(4)[:,i]-sp.eye(4)[:,j];return v*v.T
    a,b,c,d=sp.symbols('a b c d')
    F=line(0,1)+a*line(0,3)+b*line(1,2)
    T=line(0,2)+line(1,3)+c*line(0,3)+d*line(1,2)
    print('square',sp.solve(list(F*T-T*F),[a,b,c,d],dict=True))
    print('rank witness det',sp.Matrix([[-3840,-7980,-9672,1344],[-3392,-7786,-6390,252],[-2176,-4584,-4208,280],[-1776,-4778,-7166,1352]]).det())
    xs=[x for x in range(4096) if not x&591]
    rows=[data(E(x)) for x in xs]
    A=sp.Matrix([list(r[1][:40]) for r in rows])
    sol=A.gauss_jordan_solve(sp.ones(64,1))[0]
    sol=sol.subs({k:0 for k in sol.free_symbols})
    print('face rank',A.rank(),'distinct rows',len(set(tuple(r) for r in A.tolist())),'constant identity',[(i,v) for i,v in enumerate(sol) if v])
    assert A*sol==sp.ones(64,1)
    P=list(aut(D,E(3504)))
    print('same marked cell possible', [i for i in range(20) if any(p[i][0]==i for p in P)])
    print('preserves all displayed labels',sum(all(labels[k]==labels[p[k[0]][0],p[k[0]][1][k[1]]] for k in ports) for p in P))
    compare=sp.zeros(40,1)
    for p in aut(D):
        for k,z in enumerate(sol):
            a,r=divmod(k,4);b,t=p[a];v=b,t[r]
            if b>=10:v=pair(D,v)
            compare[4*v[0]+v[1]]+=z/24
    print('symmetrized if valid',A*compare==sp.ones(64,1),[(str(c),[i for i,w in enumerate(compare) if w==c]) for c in set(compare)])
    W=np.array([[(-1)**((x&s).bit_count()) for s in xs] for x in xs],dtype=np.int64)
    vals=np.array([[R[2],*R[1][:40]] for R in rows],dtype=np.int64)
    coef=W@vals
    pairs=[bits(x) for x,v in zip(xs,coef[:,0]) if v and x]
    assert pairs==[list((i,j)) for i,j in sorted(((i,j) for i,j in combinations(bits(3504),2) if support(D,ms[i].c)&support(D,ms[j].c)),key=lambda t:sum(1<<k for k in t))]
    print('ring coupled pairs exactly share cells',pairs)
    I=np.eye(64,dtype=np.int64)
    # Test lambda=1. Proved for any real lambda in the note
    Q={i:np.diag(W[:,xs.index(1<<i)])+I[[xs.index(x^(1<<i)) for x in xs]]-I for i in bits(3504)}
    C=np.zeros((41,64,64),dtype=np.int64)
    for j,x in enumerate(xs):
        if not coef[j].any():continue
        v=I
        for i in bits(x):v=v@Q[i]
        C+=coef[j,:,None,None]*v
    assert np.array_equal(C.sum(2).T,64*vals)
    assert np.array_equal(C,C.transpose(0,2,1))
    assert all(np.array_equal(a@b,b@a) for a,b in combinations(C,2))
    print('row sums, symmetry and pair commutators pass',len(C))
    den=int(sp.ilcm(*(v.q for v in sol)))
    assert sum(int(v*den)*C[1+i] for i,v in enumerate(sol)).tolist()==(den*64*I).tolist()
    def U(i,t):return expm(1j*t*C[i]/64)
    u,v=U(1,.4),U(7,.7)
    print('unitary, order and action residuals',np.linalg.norm(u@u.conj().T-I),np.linalg.norm(u@v-v@u),np.linalg.norm(u-I))
    # Original symmetrized face kinetics on restricted cube
    K=np.zeros((40,64,64),dtype=np.int64)
    for j,x in enumerate(xs):
        for i in bits(3504):
            if x>>i&1:continue
            k=xs.index(x^(1<<i));cols=[4*a+r for a,r in ms[i].c]
            w=(rows[j][0]+rows[k][0])[:40,cols].sum(1)
            h=I[j]-I[k];K+=w[:,None,None]*np.outer(h,h)
    for i,j in combinations(range(40),2):
        B=K[i]@K[j]-K[j]@K[i]
        m=next(((xs[z],v) for z,v in enumerate(B[0]) if v and xs[z].bit_count()==2),None)
        if m:print('old sym kinetic witness at 0, faces, target, numerator /576',i,j,m);break
    # Does ring operator map class-constant functions back into class-constant functions?
    cl={0:1}
    for x in xs[1:]:
        y=x^(x&-x);p=next(aut(E(y),S[cl[y]]))
        a=transport(E(x),p);cl[x],=[m.dest for m in L[cl[y]] if m.after==a]
    B=np.array([[cl[x]==c for c in sorted(set(cl.values()))] for x in xs],int)
    for name,M0 in [('ring',C[0]),('single',sum(Q.values()))]:
        r=M0@B
        print(name,'class-constant preserved',all(np.array_equal(r[a],r[b]) for a,b in combinations(range(64),2) if cl[xs[a]]==cl[xs[b]]))
    cycle=[4,5,10,11,7,8]
    for x in xs:
        orbit={sum(1<<cycle[(shift+sign*cycle.index(i))%6] for i in bits(x))^z for shift in range(6) for sign in (-1,1) for z in (0,3504)}
        assert orbit=={y for y in xs if cl[x]==cl[y]}
    print('unlabelled classes exactly D6 plus complement orbits')
    # Preserve diagonal instead of row sums. Each factor changes sign under global complement
    T={}
    for i in cycle:
        Z=np.diag(W[:,xs.index(1<<i)])
        X=I[[xs.index(x^(1<<i)) for x in xs]]
        T[i]=Z-1j*Z@X
    U=48*I+sum(T[i]@T[j] for i,j in pairs)
    assert np.array_equal(U.conj().T,U) and np.array_equal(U.diagonal(),vals[:,0])
    r=U@B
    assert all(np.array_equal(r[a],r[b]) for a,b in combinations(range(64),2) if cl[xs[a]]==cl[xs[b]])
    print('Y completion descends on orbit functions, induced scalar rows',r[[xs.index(next(x for x in xs if cl[x]==j)) for j in sorted(set(cl.values()))]])
    print('constant row sum preserved',np.array_equal(U.sum(1),vals[:,0]))
    n=B.sum(0);print('class multiplicities, symmetry',[(i,int(j),autos[ids[i]],int(j)*autos[ids[i]]) for i,j in zip(sorted(set(cl.values())),n)])
    print('Y completion disagrees with inverse symmetry measure for raw class values?',any(j*autos[ids[i]]!=48 for i,j in zip(sorted(set(cl.values())),n)))
    a=np.array([autos[ids[i]] for i in sorted(set(cl.values()))])
    V=B@np.diag(1/np.sqrt(n*a))
    assert np.max(abs(V.T@V-np.diag(1/a)))<1e-12
    H=np.diag(a)@V.T@U@V
    assert np.max(abs(V@H-U@V))<1e-12
    print('weighted class propagation error',np.linalg.norm(V@H-U@V))
    print('weighted self adjoint error',np.linalg.norm(np.diag(1/a)@H-H.conj().T@np.diag(1/a)))
if __name__=='__main__':run()
