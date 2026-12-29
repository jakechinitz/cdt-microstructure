from levels import *
from functools import lru_cache
def fit_arcs(mode,stem,chosen):
    file=stem if mode=='turn' else '../Local mixing/'+stem
    p,sg,f,G,H=mesh(file);n=len(p);v=p.max()+1
    vert=np.unique(np.loadtxt(file+'.txt',dtype=int)[:,:5])
    ix={int(x):i for i,x in enumerate(vert)}
    cuts=[tuple(sorted(ix[x] for x in seq)) for seq in chosen]
    faces={w:i for i,F in enumerate(cuts) for w in C(F,4)}
    walls={};nb=defaultdict(set);pos={};neg={}
    for z,row in enumerate(p):
        for i,x in enumerate(row):
            w=tuple(sorted(set(row)-{x}))
            if w in faces:
                j=faces[w]
                if sg[z,:,i].max()>0:pos[j]=z
                else:neg[j]=z
            elif w in walls:
                y=walls.pop(w);nb[y].add(z);nb[z].add(y)
            else:walls[w]=z
    assert not walls
    N=len(cuts);order=[];cells=[];k=0
    for _ in range(N):
        order.append(k);q=[pos[k]];seen=set(q)
        for x in q:
            for y in nb[x]:
                if y not in seen:q.append(y);seen.add(y)
        cells.append(q)
        (k,)=[i for i,y in neg.items() if y in seen]
    assert k==0 and len(set(order))==N and sum(map(len,cells))==n
    a=sg.sum(1)[:,1:].astype(float)
    a/=np.sqrt(-np.einsum('ni,nij,nj->n',a,G,a))[:,None]
    e,Q=np.linalg.eigh(H+a[:,:,None]*a[:,None,:])
    B=(Q[:,:,1:]*np.sqrt(e[:,None,1:])).transpose(0,2,1)
    L=np.concatenate((a[:,None,:],B),axis=1)
    L5=np.concatenate((-L.sum(axis=2,keepdims=True),L),axis=2)
    M=2*G
    J=np.rint(np.linalg.inv(M)*np.linalg.det(M)[:,None,None]).astype(int).astype(object)
    D=10**16
    @lru_cache(None)
    def fit(i,j):
        m=np.array(sum([cells[x%N] for x in range(i,j)],[]))
        F=cuts[order[i%N]];E=cuts[order[j%N]]
        vm=sorted(set(p[m].ravel())-set(F)-set(E));b=len(vm)
        ids=np.zeros(v,int);ids[vm]=np.arange(b)+1;ids[list(E)]=b+1
        q=ids[p[m]]
        Ld=L5[m]
        Z=sp.coo_matrix((Ld.ravel(),(np.arange(4*len(m)).repeat(5),np.repeat(q,4,axis=0).ravel())),shape=(len(m)*4,b+2)).tocsc()
        A=sp.hstack((-Z[:,1:-1],sp.csc_matrix(np.tile([1.,0,0,0],len(m))[:,None])),format='csc')
        rhs=Z[:,-1].toarray().ravel()
        P=sp.csc_matrix((b+1,b+1));c=np.zeros(b+1);c[-1]=-1
        settings=cb.DefaultSettings();settings.verbose=False;settings.max_threads=1
        settings.tol_gap_abs=1.e-13;settings.tol_gap_rel=1.e-13;settings.tol_feas=1.e-13;settings.static_regularization_constant=1.e-12
        cones=[cb.SecondOrderConeT(4) for _ in m]
        sol=cb.DefaultSolver(P,c,A,rhs,cones,settings).solve()
        u=np.array([0]+[round(x*D) for x in sol.x[:-1]]+[D],dtype=object)
        if b and (min(u[1:-1])<=0 or max(u[1:-1])>=D):return None
        t=u[q];g=t[:,1:]-t[:,0,None]
        sq=((g[:,None,:]@J[m])@g[:,:,None]).ravel()
        if min(sq)<=0 or min((t[:,None,:]-t[:,:,None])[sg[m]==1])<=0:return None
        return m,t
    # Longest circular subsequence with a certified interval on every arc.
    best=[]
    for start in range(N):
        paths={start:[]}
        for j in range(start+1,start+N+1):
            for i in sorted(paths,key=lambda x:len(paths[x]),reverse=True):
                if j-i<N and fit(i%N,i%N+j-i) is not None:
                    paths[j]=paths[i]+[(i%N,i%N+j-i)];break
        if len(paths.get(start+N,[]))>len(best):best=paths[start+N]
        if len(best)==N:break
    ids=[order[i] for i,j in best]
    if best:
        t=np.zeros(p.shape,object)
        for k,(i,j) in enumerate(best):
            m,vals=fit(i,j);t[m]=vals+k*D
        # Recover vertex potentials from the per-piece differences.
        den=len(best)*D
        nb2=defaultdict(dict)
        for local,ss,w in zip(t,p,f.astype(int)):
            for i,j in C(range(5),2):
                delta=local[j]-local[i]-int(w[j]-w[i])*den
                assert nb2[ss[i]].setdefault(ss[j],delta)==delta
                assert nb2[ss[j]].setdefault(ss[i],-delta)==-delta
        y=np.full(v,None,dtype=object);y[0]=0;q=[0]
        for x in q:
            for j,d in nb2[x].items():
                if y[j] is None:q.append(j);y[j]=y[x]+d
                assert y[j]==y[x]+d
        assert exact(file,y,den) and verify_slices(p,f,y,den,[cuts[i] for i in ids])
        with open(f'{mode}_{stem}_arc.clk','x') as out:print(den,*y,file=out)
    print(mode,stem,N,len(best),flush=True)
    return dict(mode=mode,stem=stem,maximum=N,simultaneous=len(best),indices=' '.join(map(str,ids)))
if __name__=='__main__':save('arcs.csv',[fit_arcs(mode,s,cuts) for (mode,s),cuts in packs().items()])
