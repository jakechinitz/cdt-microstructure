"""Raw area-weighted deficit proxy. Geometry input only, with a separate sampling manifest."""
from curvature import *
from collections import defaultdict
tr=np.array(list(itertools.combinations(range(5),3)))
def normals(x):
    a=x[...,tr[:,1],:]-x[...,tr[:,0],:]
    b=x[...,tr[:,2],:]-x[...,tr[:,0],:]
    w=np.sqrt(dot(a,a)*dot(b,b)-dot(a,b)**2)
    return np.cross(a[...,1:],b[...,1:])/w[...,None],(a[...,0,None]*b[...,1:]-b[...,0,None]*a[...,1:])/w[...,None],w/2
def projected(x):
    e,m,_=normals(x)
    out=np.einsum('...ia,kab,...ib->...ik',e,Q,m)
    assert abs(dot(e,m)).max()<1e-10
    return out
@lru_cache(None)
def simplex(nt):
    t=(np.arange(5)>=nt).astype(int)
    X=pose(t)
    G=np.linalg.inv(np.c_[X,np.ones(5)])[:4].T
    G=unit(G)
    angle=np.array([np.arccos(-G[a]@G[b]) for a,b in [sorted(set(range(5))-set(row)) for row in tr]])
    V=abs(np.linalg.det(X[1:]-X[0]))/24
    area=normals(X)[2]
    assert np.allclose(area,np.where(np.ptp(t[tr],axis=1)>0,3.,1.)*np.sqrt(3)/4)
    return X,angle,V,area
def index(v,t,n):
    s=t[v];l=np.where(np.ptp(s,1)>1,s.max(1),s.min(1))
    h=(s-l[:,None])%n
    assert h.max()==1
    nt=5-h.sum(1)
    assert 1<=nt.min()<=nt.max()<=4
    order=np.argsort(h,axis=1,kind='stable')
    return l,nt,np.take_along_axis(v,order,axis=1),order
def sortedkeys(v,faces,n):
    keys=np.empty((len(v),len(faces)),np.int64)
    assert int(n)**len(faces)<2**63 if len(faces)<5 else int(n)**len(faces[0])<2**63
    for j,row in enumerate(faces):
        q=np.sort(v[:,row],axis=1)
        out=q[:,0].astype('int64')
        for a in q.T[1:]:out=out*n+a
        keys[:,j]=out
    return keys
def weight(v,nt,n):
    keys=sortedkeys(v,tr,n)
    _,id_,cnt=np.unique(keys.ravel(),return_inverse=True,return_counts=True)
    assert min(cnt)>=3
    del keys
    labels,al,vo,ar=map(np.stack,zip(*(simplex(k) for k in range(1,5))))
    defect=2*np.pi-np.bincount(id_,weights=al[nt-1].ravel())
    shares=(defect/cnt)[id_].reshape(len(v),10)*ar[nt-1]
    assert abs(shares.sum()-np.sum(ar[nt-1]*(defect/cnt)[id_].reshape(len(v),10)))<1e-6
    return shares,vo[nt-1]
def local(v,t,nbr,i,shares,vol,nt):
    bag=[(i,-1,simplex(nt[i])[0])]
    done=set();num=np.zeros(5);den=0.;record=[]
    for depth in range(3):
        nxt=[];mult=Counter(j for j,_,_ in bag)
        for j,back,Y in bag:
            if j not in done and mult[j]==1:
                num+=shares[j]@projected(Y);den+=vol[j]
            if depth==2:continue
            for m,h in enumerate(nbr[j]):
                if h==back:continue
                a,b=np.where(v[j,:,None]==v[h,None,:])
                assert len(a)==4 and m not in a
                r=10-b.sum()
                A=np.empty((5,4));A[b]=Y[a]
                A[r]=unfold(Y[a],Y[m],np.where(t[v[h,r]]==t[v[j,a]],1.,7.))
                nxt.append((h,j,A))
        done.update(mult)
        record.append([float(den),*(num/den).tolist()])
        bag=nxt
    return record
def main():
    out=[]
    for item in json.loads((here/'two.json').read_bytes()):
        guard.gate()
        pid=item['parent'];sw=item['sweep']
        f=root/f'block_{sw:08d}'/f'{pids.index(pid)}.npz'
        assert sha(f)==item['source']
        with np.load(f) as z:p=z['p'].copy();t=z['v'][:,1].copy()
        l,nt,v,o=index(p[:,1:6],t,40)
        nbr=np.take_along_axis(p[:,6:],o,axis=1)
        w,V=weight(v,nt,len(t))
        ids=[s['i'] for s in item['samples']]
        B=np.array([local(v,t,nbr,i,w,V,nt) for i in ids])
        sigma=np.sqrt((B[:,:,1:]**2).mean((0,2)))
        out.append(dict(parent=pid,sweep=sw,source=item['source'],ids=ids,vol_and_B=B,sigma=sigma))
        print(pid,sw,sigma,guard.mem(),flush=True)
    put(here/'noise.json',out)
    sig=np.sqrt(np.mean(np.array([q['sigma'] for q in out])**2,0))
    print('pooled',sig)
    for L in [8,16,32]:
        for amp in (.01,.1,.3):
            b=amp/2*(2*np.pi/L)**2
            print(L,amp,b,np.ceil((3*sig/b)**2).astype(int))
if __name__=='__main__':
    job=guard.limit()
    main()
