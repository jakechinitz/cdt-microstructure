from review import *
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.stats import spearmanr
def gauge(n,edges,check=False):
    a,b,v=map(np.array,zip(*edges));m=len(v)
    B=coo_matrix((np.tile([-1.,1.],m),(np.repeat(np.arange(m),2),np.column_stack((a,b)).ravel())),shape=(m,n)).tocsc()[:,1:]
    H=B.T@B
    def fit(y):
        r=y-B@spsolve(H,B.T@y)
        assert np.linalg.norm(B.T@r,np.inf)<1e-9
        return np.sqrt(np.mean(r*r))
    x=fit(v)
    if check:
        z=fit(-v+B@np.sin(np.arange(n-1)))
        assert abs(z-x)<1.e-10
    return x
def response(data,check):
    P=adjacency(data);ids={x:i for i,x in enumerate(P)}
    prim=gauge(len(P),[(ids[x],ids[y],w) for x in P for y,w in P[x] if x<y],check)
    edges=[];walls={}
    for i,r in enumerate(data):
        v=r[:5];T=[(a,b) if s>0 else (b,a) for (a,b),s in zip(C(v,2),r[5:]) if s]
        for x in v:
            w=tuple(sorted(set(v)-{x}))
            s=int(all(b==x for a,b in T))-int(all(a==x for a,b in T))
            if w in walls:
                j,c=walls.pop(w);assert c==-s
                edges.append((i,j,s/10))
            else:walls[w]=(i,s)
    assert not walls and len(edges)*2==5*len(data)
    return prim,gauge(len(data),edges,check)
def probe():
    for q in [3,10,53]:
        assert abs(gauge(q,[(i,(i+1)%q,int(i==0)) for i in range(q)],True)-1/q)<1e-12
    rows=[];out=[]
    for n in names:
        d=lengths(n);begin=len(rows)
        def push(sw,data):
            p,u=response(data,sw==0)
            rows.append(dict(name=n,sweep=sw,L=min(d[sw]),primal=p,dual=u))
        push(0,[tuple(map(int,t.split())) for t in Path(n+'_0.txt').read_text().splitlines()])
        with open(n+'.bin','rb') as f:
            for sw in range(20,6001,20):
                j,N=struct.unpack('<ii',f.read(8));assert j==sw
                data=f.read(30*N)
                if sw%100==0:push(sw,list(struct.iter_unpack('<15h',data)))
        a=rows[begin+1:]
        x=np.array([r['L'] for r in a]);z=dict(name=n,low=int(sum(x<=7)),high=int(sum(x>=8)))
        for k in ['primal','dual']:
            y=np.array([r[k] for r in a]);z[k+'0']=rows[begin][k];z[k+'_late']=y[30:].mean()
            z[k+'_ratio']=y[x<=7].mean()/y[x>=8].mean() if z['high'] and z['low'] else ''
            z[k+'_rho']=spearmanr(x,y).statistic
        print(z,flush=True);out.append(z)
    prev.save('probe.csv',rows);prev.save('response.csv',out)
if __name__=='__main__':probe()
