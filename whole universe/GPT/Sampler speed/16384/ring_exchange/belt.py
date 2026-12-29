from cuts import *
def belts(A,d,S,x,N):
 L,W,C,G=side(A,d,S,x)
 M=len(L);P=[f for f in W if not any(d[x,v] for v in f)]
 K=defaultdict(list)
 for i,f in enumerate(P):
    for v in f:K[f-{v}].append(i)
 assert all(len(g)==2 for g in K.values())
 J=defaultdict(set)
 for i,j in K.values():J[i].add(j);J[j].add(i)
 faces=list(W);p,q=np.array(list(W.values())).T
 rows=np.r_[p,q];cols=np.r_[q,p];vals=np.ones(len(rows),dtype=np.int32)
 zero=[{v for v in a if not d[x,v]} for a in L]
 assert max(map(len,zero))==3
 rng=np.random.default_rng(177)
 for seed in range(N):
    i=int(rng.integers(len(P)));todo=[i];seen={i}
    for j in todo:
        ns=sorted(J[j]-seen);rng.shuffle(ns);todo.extend(ns);seen.update(ns)
    a=set(todo[:int(rng.uniform(.22,.78)*len(P))]);b=set(todo)-a
    sides=[set().union(*(P[i] for i in e)) for e in (a,b)]
    belt=sides[0]&sides[1]
    loop={f for f,(i,j) in K.items() if (i in a)!=(j in a)}
    if len(belt)!=len(loop) or any(sum(v in e for e in loop)!=2 for v in belt):continue
    U={next(iter(belt))};Q=list(U)
    for u in Q:
        for f in loop:
            if u in f:Q.extend(f-U);U.update(f)
    if U!=belt:continue
    lock={}
    for j,g in enumerate((a,b)):
        for i in g:
            for v in P[i]:
                lock[P[i]-{v}]=j
            lock[P[i]]=j
    g0=[];g1=[]
    for i,r in enumerate(zero):
        if not r or (len(r)==1 and r<=belt) or frozenset(r) in loop:continue
        u=int(r<=sides[1]) if len(r)==1 else lock[frozenset(r)]
        (g0,g1)[u].append(i)
    lo=np.full(len(g0),M);hi=np.full(len(g1),M+1)
    B=csr_matrix((np.r_[vals,lo*100,hi*100],(np.r_[rows,lo,g1],np.r_[cols,g0,hi])),shape=(M+2,M+2))
    y=maximum_flow(B,M,M+1)
    if y.flow_value>220:continue
    ii=breadth_first_order(B-y.flow,M,return_predecessors=False);u=np.zeros(M,bool);u[ii[ii<M]]=1
    if u.sum()>M//2:u=~u
    F={faces[i] for i in np.where(u[p]!=u[q])[0]}
    assert len(F)==y.flow_value
    if any(sum((e<=f and d[x,next(iter(f-e))]==h) for f in F)!=1 for e in loop for h in (1,-1)):continue
    I=set(np.where(u)[0].tolist())
    if len(I)-len(F)<.1*M:continue
    if checks(F,L,I):yield len(F),len(I),I,L,F
if __name__=='__main__':
 for t in times[:2]:
    _,A,d,S,D=load(t);x=max(D,key=D.get)
    L=sorted(belts(A,d,S,x,300),key=lambda v:v[0]-v[1]);out='';uni=set()
    for f,l,I,H,F in L:
        if frozenset(I) in uni:continue
        uni.add(frozenset(I))
        out+=f'{x} {f} {l}\n'
        for k in sorted(I):out+=' '.join(map(str,sorted(H[k])))+'\n'
        for p in sorted(map(sorted,F)):out+=' '.join(map(str,p))+'\n'
        if len(uni)==5:break
    print(t,len(L),len(uni),[(r[0],r[1]) for r in L[:5]],flush=True)
    save(home/str(t)/'belt.txt',out.encode())
