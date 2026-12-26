"""Timing and paired single precision link emulation on small graphs.
Local arithmetic in double precision. The inverse at finite precision
tests numerical accuracy only."""
from verify import *
from limit import envelope
import circuit
def fp(z):
    return z.astype(np.complex64).astype(np.complex128)
def tree():
    mat=blocks(63).toarray();q=[27];children=[[] for _ in range(54)]
    for i in q:
        for j in np.nonzero(mat[i])[0]:
            if j not in q:children[i].append(j);q.append(j)
    H=split_matrix();R={};Q={}
    for i in q[::-1]:
        stack=np.vstack([H[i]]+[R[j] for j in children[i]])
        if i==27:Q[i]=stack
        else:Q[i],R[i]=np.linalg.qr(stack,mode='reduced')
    return q,children,Q
def duration(slack):
    q,children,Q=tree()
    # first 3 messages carry mask and offsets down the tree. Subsequent
    # messages carry compressed signal coefficients, one (field,p) pair each.
    ready={27:0};depth={27:0};finish=14+slack
    for i in q:
        for j in children[i]:
            depth[j]=depth[i]+1
            t=max(ready[i],depth[j]+2)
            for _ in range(Q[j].shape[1]):
                t+=1
                while t==finish+1 or (finish+2<=t<=finish+29 and ((t-finish)%2==0)==(i<27)):t+=1
            ready[j]=t
    return max(ready.values()),finish+29
def treepass(x,old,children):
    q,kids,Q=tree()
    vals=x[old].copy();vals[:,0]=fp(vals[:,0])
    data={27:vals};res=np.zeros(children.shape,complex)
    for i in q:
        d=data[i]@Q[i].T
        res[:,i]=d[:,0]
        a=1
        for j in kids[i]:
            b=a+Q[j].shape[1];data[j]=fp(d[:,a:b]);a=b
    return res
def rounded_step(x,g,s,ix,sign):
    if sign==1:x[:,1:]*=-1
    x=reflect(x,s);x[:,1:]=fp(x[g.adj,ix]);x=reflect(x,s)
    if sign==-1:x[:,1:]*=-1
    return x
def simulate(a,g,c):
    ia,ib,children,old=route_counts(a,g)
    x=np.random.default_rng(120).normal(size=(2,len(ia)));x=x[0]+1j*x[1]
    buf=np.zeros((2,len(ib),5),complex)
    buf[0,ib,0]=x[ia];buf[0,children,0]=x[old]@split_matrix().T
    exact=lattice(buf,g,c)
    buf[0,children,0]=treepass(x,old,children)
    original=circuit.step
    try:
        circuit.step=rounded_step
        answer=lattice(buf,g,c);reverse=lattice(answer,g,c,True)
    finally:circuit.step=original
    return dict(forward=np.linalg.norm(exact-answer)/np.linalg.norm(x),norm=abs(np.linalg.norm(answer)/np.linalg.norm(x)-1),reverse=np.linalg.norm(reverse-buf)/np.linalg.norm(x))
def cost(degree=29):
    extra=next(i for i in range(12) if duration(i)[0]<=duration(i)[1])
    rounds=2+13+2+14+extra+1+28+1+2*degree
    force=sum(preset[:5])+5-int(degree==31)
    return dict(extra=extra,signals_finish=duration(extra)[0],geometry_finish=duration(extra)[1],release=rounds,force=force,total=4*rounds+force)
if __name__=='__main__':
    path=directory/sys.argv[1]
    c=np.array(json.loads(path.read_text())['ideal'])
    d=cost(len(c)-1);print(d,flush=True)
    o=out('packets');save(o/'budget.json',d)
    for r in ('threshold','seed'):
        op=Update(coeff());a=op(np.zeros((7,)*3,bool),settings);rows=[]
        for m in fronts(7,1201,r):
            b=op(m,settings);rows.append(simulate(a,b,c));a=b
        print(r,max(y['forward'] for y in rows),flush=True)
        save(o/(r+'.json'),rows)
