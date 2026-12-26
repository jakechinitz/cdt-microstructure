"""Independent event profile tests using the earlier three-layer table. Run with -B."""
from face_clock_check import getdata,L,U,M,swaps,up,B,autos,en,ix,web,point,Counter,defaultdict
from route_symmetry import adj
from itertools import combinations
import math, networkx as nx
import numpy as np
from scipy import sparse, linalg
assert __debug__
def cuts(D):
    g=nx.Graph((i,v) for (i,r),(v,u) in D.items())
    n=len(g)
    if n==10:return
    for e,f in combinations(list(g.edges),2):
        g.remove_edges_from((e,f));z=nx.node_connected_component(g,0);g.add_edges_from((e,f))
        if len(z)==n:continue
        for u in (z,set(g)-z):
            if len(u)==10:yield u
def build():
    src={**L,**M,**B}
    A=autos.copy();names=ix.copy()
    tbl={c:([(m,j,autos[j]) for m,j in swaps.get(c,[])],[(k,j,autos[j]) for k,_,j in {**U,**up}[c]],[]) for c in [*L,*M]}
    for c,s,a,b in getdata():
        tbl[c]=(s,a,b)
        for m,j,t in s+a:
            assert A.setdefault(j,t)==t
            names.setdefault(j,len(names))
    sizes={};out=[];cnt=Counter();st=Counter()
    for c,s in src.items():
        i=names[c];N=len(s)//2;sizes[i]=N
        sw,add,back=tbl[c]
        V,q,F,_=point(web(s));faces=dict(zip(s,F))
        ps=set(q);events=[]
        for side in cuts(adj(s)):
            pocket={V((k,j)) for k in side for j in range(10)}
            old={V((k,j)) for k in set(range(N))-side for j in range(10)}
            seam=frozenset(old&pocket)
            assert len(pocket)==20 and len(seam)==6 and seam in F
            events.append((pocket,seam))
        down=[(0,frozenset(x for x in q if q[x]<1))]*2 if c==en else [(names[j],frozenset(V((a+kind*15,p)) for kind,a,p in slots)) for slots,j in back]
        assert Counter(seam for pocket,seam in events)==Counter(seam for j,seam in down)
        st[N,len(events)]+=1
        links=defaultdict(Counter)
        for m,j,_ in sw:
            for k in (m[:2],m[2:4]):links[1,names[j]][faces[k]]+=1
            assert sizes.setdefault(names[j],N)==N
        for k,j,_ in add:
            links[2,names[j]][faces[k]]+=1
            assert sizes.setdefault(names[j],N+10)==N+10
        for j,seam in down:links[2,j][seam]+=3
        def row(label,P):
            r=[]
            for (kind,j),counter in links.items():
                val=sum(k*len(P&b) for b,k in counter.items())
                if val and i!=j:r.append((kind,j,val))
            return label,i,sum(q[p] for p in P),r
        out.append(row('all',ps))
        for pocket,seam in events:
            out.extend([row('event',pocket),row('core',pocket-seam),row('seam',seam)])
        cnt.update({j for k,j in links})
    assert len(sizes)==len(names)
    print('events per size',st,'all sizes',Counter(sizes.values()))
    return out,np.array([sizes[k] for k in range(len(names))]),np.array([A[k] for k in names]),cnt
def make(rows,mode='all',h=1,beta=26893,cap=None,ns=None,swap=True):
    # input signed strength h/5, system multiplied by 9,000,000
    for label,i,b,links in rows:
        if label!='all' and label not in mode.split('+'):continue
        if cap and i>={20:20,30:174}[cap]:continue
        row=Counter({i:-45*beta*b})
        for k,j,v in links:
            if (cap and j>={20:20,30:174}[cap]) or (k==1 and not swap):continue
            u=385500*v if k==1 else -100000*h*v
            row[i]+=u;row[j]-=u
        yield i,{j:r for j,r in row.items() if r}
def exact(rr,cnt,n):
    # Rational elimination. Each pivot can only refer to later pivots or free variables.
    def order(k):return (0,cnt[k],k) if k>=n else (1,0,-k)
    piv={}
    for i,row in rr:
        row=row.copy()
        while row:
            j=min(row,key=order)
            if j not in piv:
                g=math.gcd(*row.values())
                piv[j]={k:z//g for k,z in row.items()}
                break
            p=piv[j];a=p[j];b=row[j];g=math.gcd(a,b);a//=g;b//=g
            row={k:r*a for k,r in row.items()}
            for k,s in p.items():row[k]=row.get(k,0)-b*s
            row={k:r for k,r in row.items() if r}
            if row:
                g=math.gcd(*row.values())
                if g!=1:row={k:z//g for k,z in row.items()}
    return piv
def mat(rr,n,a):
    v=[];x=[];y=[]
    for i,(_,row) in enumerate(rr):
        for j,r in row.items():v.append(r/9000000);x.append(i);y.append(j)
    return sparse.csr_matrix((v,(x,y)),shape=(len(rr),n))@sparse.diags(np.sqrt(a[:n]))
def proj(rr,ns,a,rank):
    R=mat(rr,len(ns),a)
    G=(R@R.T).toarray()
    vals,U=linalg.eigh(G)
    if rank==0:return
    e=np.zeros(len(ns));e[0]=1
    U=U[:,-rank:];p=e-R.T@(U@((U.T@(R@e))/vals[-rank:]))
    s=p@p
    assert abs(s-p[0])<1e-6 and np.linalg.norm(R@p)<1.e-5
    share=[float(p[ns==k]@p[ns==k]/s) for k in (10,20,30,40)]
    return round(s,11),np.round(share,8),np.linalg.norm(R@p)
def run(dataset):
    rows,ns,a,cnt=dataset
    for mode in ('all','event','core','seam','event+seam'):
        for h,b in [(1,26893),(5,26893),(-1,26893),(1,0),(5,0)]:
            rr=list(make(rows,mode,h,b));piv=exact(rr,cnt,174)
            print('free',mode,h,b,'rows,rank,seed forced,entry pivot',len(rr),len(piv),0 in piv,1 in piv,'projection',proj(rr,ns,a,len(piv)) if 0 not in piv else piv[0],flush=True)
    for cap in [20,30]:
        n={20:20,30:174}[cap]
        for h,b in [(1,26893),(5,26893),(-1,26893),(1,0),(5,0)]:
            rr=list(make(rows,'all',h,b,cap,ns))
            assert [i for i,row in rr]==list(range(n))
            piv=exact(rr,cnt,n)
            print('closed uniform',cap,h,b,'rank,seed forced',len(piv),0 in piv,flush=True)
if __name__=='__main__':run(build())
