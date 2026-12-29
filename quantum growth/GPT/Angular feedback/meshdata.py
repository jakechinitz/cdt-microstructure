"""Measure each mesh in the reachable component. Raw move counts are diagnostics only."""
from catalogue import *
from angles import checklinks,c,alpha
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
@njit
def measure(n,X,T,co,idx):
    Y=np.zeros((len(X),5))
    faces=np.zeros(1024,np.int64)
    adj=np.zeros((36,4),np.int32)
    for ii in range(len(X)):
        t=T[ii];a=X[ii];faces[:]=-1;val=np.zeros(n,np.int64)
        for i in range(t):
            for j in range(4):
                u=co[a[i],j];val[u]+=1
                f=a[i]^(1<<u)
                if faces[f]>=0:
                    h=faces[f];adj[h//4,h%4]=i;adj[i,j]=h//4
                    faces[f]=-2
                else:
                    assert faces[f]==-1
                    faces[f]=4*i+j
        # Every missing combinatorial tetrahedron has four existing faces.
        miss=-t
        for m in range(1<<n):
            if idx[m]<0:continue
            ok=1
            for v in range(4):
                if faces[m^(1<<co[m,v])]!=-2:
                    ok=0;break
            miss+=ok
        assert miss>=0 and faces.max()<0
        step=np.zeros(36,np.int32);queue=np.zeros(36,np.int32)
        total=0;diam=0
        for i in range(t):
            step[:]=-1;step[i]=0;queue[0]=i;pos=1
            for j in range(t):
                x=queue[j]
                for k in range(4):
                    z=adj[x,k]
                    if step[z]<0:
                        queue[pos]=z;pos+=1
                        step[z]=step[x]+1
                        total+=step[z];diam=max(step[z],diam)
            assert pos==t
        Y[ii,0]=total/(t*(t-1));Y[ii,1]=val.max()/t
        Y[ii,2]=Y[ii,1]*n/4;Y[ii,3]=miss;Y[ii,4]=diam
    return Y
def assess(n):
    D=np.load('spheres'+str(n)+'.npz')
    X,T,h,ptr=[D[k] for k in ['X','T','hops','ptr']]
    idx,co=tables(n)
    Y=measure(n,X,T,co,idx)
    A=csr_matrix((np.ones(len(h),np.int32),h,ptr),shape=(len(T),)*2)
    A.sum_duplicates()
    assert (abs(T[A.indices]-np.repeat(T,np.diff(A.indptr)))==1).all()
    A.data[:]=1
    assert (A!=A.T).nnz==0 and connected_components(A)[0]==1
    rng=np.random.default_rng(2486)
    # Independent count of legal moves, manifold tests and random relabelling.
    for i in rng.choice(len(T),min(len(T),150),replace=False):
        a=X[i];t=T[i]
        cells=[tuple(co[m]) for m in a[:t]]
        assert checklinks(cells)==n
        edges=set(e for s in cells for e in combinations(s,2))
        assert len(edges)==n+t
        faces=set(f for s in cells for f in combinations(s,3))
        up=sum(tuple(sorted(set(u)^set(v))) not in edges for u,v in combinations(cells,2) if len(set(u)&set(v))==3)
        down=0
        for e in edges:
            star=[s for s in cells if set(e)<=set(s)]
            if len(star)==3 and tuple(sorted(set.union(*map(set,star))-set(e))) not in faces:down+=1
        assert up+down==ptr[i+1]-ptr[i]
        perm=rng.permutation(n)
        b=np.array([sum(1<<perm[j] for j in cell) for cell in cells],np.int32)
        assert canon(a,t,n,idx,co)==canon(b,t,n,idx,co)
    with open(f'metrics{n}.npz','xb') as o:np.savez_compressed(o,Y=Y)
    print(n,len(T),'arcs',A.nnz,'raw',len(h),flush=True)
    return T,Y,A.nnz//2,len(h)
def report(n,T,Y,w,q,count,moves):
    d,b,load,miss,diam=Y.T
    fit=np.unique(T)
    eligible=np.array([t for t in fit if np.count_nonzero(T==t)>=10])
    slope=np.polyfit(np.log(eligible),np.log([np.mean(d[T==t]) for t in eligible]),1)[0] if len(eligible)>=3 else ''
    for t in fit:
        a=T==t
        w.writerow([n,t,a.sum(),*(Y[a].mean(0)),np.mean((miss[a]==0)&(load[a]<=1.25+1e-12))])
    for power in [1,0,-1,16]:
        p=np.exp(power*alpha*c*(T-T.min()));p/=p.sum()
        ok=(miss==0)&(load<=1.25+1e-12)
        q.writerow([n,power,len(T),count,moves,p@T,np.bincount(T,weights=p).argmax(),p@d,p@(d/T**(1/3)),p@b,p@load,p@(miss>0),p@ok,p@diam,slope,1/(p@p)])
if __name__=='__main__':
    with open('bins.csv','x',newline='') as f,open('ensemble.csv','x',newline='') as g:
        w=csv.writer(f);w.writerow('N T classes D busiest load missing diameter healthy'.split())
        q=csv.writer(g);q.writerow('N power classes edges raw_moves tetra mode D scaled busiest load neck_prob healthy diameter slope effective'.split())
        for n in range(7,11):
            T,Y,edges,moves=assess(n)
            report(n,T,Y,w,q,edges,moves);f.flush();g.flush()
