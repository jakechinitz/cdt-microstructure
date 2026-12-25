import sys,time;src=open('/tmp/order/lib.py').read();exec(src)
import scipy.sparse as sp;from scipy.sparse.linalg import expm_multiply
L0,u0,L1,m1,u1,n2,A,n1=pickle.load(open('/tmp/begin/begin.pkl','rb'));R3=pickle.load(open('/tmp/face/layer3.pkl','rb'));s0=next(iter(L0));SZ={};aut_=dict(A);m_=Counter()
def put(c,d,N_): SZ.setdefault(d,N_);m_[c,d]+=1
SZ[s0]=10
for c in L1: SZ[c]=20
for c in n2: SZ[c]=30
for k,xk,d in u0[s0]: put(s0,d,20)
for c in L1:
    for m,d in m1[c]: put(c,d,20)
    for k,xk,d in u1[c]: put(c,d,30)
for c,sw,up,dn in R3:
    for m,d,a in sw: aut_.setdefault(d,a);put(c,d,30)
    for k,d,a in up: aut_.setdefault(d,a);put(c,d,40)
# check 1: orbits built by hand on the 20-cell webs: placements related by a symmetry
def orbits(s,ops): # ops: list of (tag, frozenset-able description under relabelling) -> use names of marked webs
    return None
bad=0;both=0
for (c,d),m in m_.items():
    if (d,c) in m_: both+=1;bad+=abs(m/aut_[c]-m_[d,c]/aut_[d])>1e-12
print('pairs with both directions stored',both,'mismatch of m/C and n/C',bad)
# marked-web test: symmetry orbit of a joining = same marked web. mark = flags hash including the face
def mark(s,k):
    n=len(s)//4;h=flags(s).reshape(2*n,24);a,r=k;return tuple(sorted(int(h[a,i]) for i,p in enumerate(P24) if p[0]==r))
er=0;tot=0
for c,s in list(L1.items()):
    C=len(set(map(int,flags(s))));sym=48*(len(s)//4)//C;cls=Counter(mark(s,k) for k in s);T=sum(v/sym for v in cls.values());tot+=1;er+=abs(T-40/sym)>1e-12
    # orbit sizes must divide the symmetry number
    er+=any(sym%v for v in cls.values())
print('20-cell webs: faces fall into symmetry orbits whose sizes divide C, all',tot,'errors',er)
ids=list(SZ);ix={c:i for i,c in enumerate(ids)};N=len(ids);sz=np.array([SZ[c] for c in ids]);C=np.array([aut_[c] for c in ids],float)
r=[];cc=[];v=[];deg=np.zeros(N)
done=set()
for (c,d),m in m_.items():
    if (d,c) in done or (c,d) in done: continue
    done.add((c,d));n=m*aut_[d]/aut_[c]
    if c==d: deg[ix[c]]+=0;continue
    r+=[ix[c],ix[d]];cc+=[ix[d],ix[c]];v+=[(m*n)**.5]*2;deg[ix[c]]+=m;deg[ix[d]]+=n
H1=sp.csr_matrix((v,(r,cc)),shape=(N,N));print('webs',N,Counter(sz.tolist()));st=ix[next(iter(n1))]
pickle.dump((ids,sz,C,H1,deg,st),open('/tmp/count/graph.pkl','wb'))
up=sum(m for (c,d),m in m_.items() if c==ids[st] and SZ[d]==30);dn=sum(m_[ids[st],d]*0+n for d,n in [(s0,60*aut_[ids[st]]/aut_[s0])]);print('start web: joinings up',up,'ways down %.0f'%dn,'| square of coherent strength up %.0f, down %.0f'%(sum(H1[st,j]**2 for j in H1[st].indices if sz[j]==30),H1[st,ix[s0]]**2))
