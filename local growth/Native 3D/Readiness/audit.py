"""Reproducible checks for the insertion, time comparison, and tensor spectrum."""
from patch import *
from waves import stencil,symbol,pack,BASIS
from aligned import Aligned,Relaxed

def whole(n,z):
    w=Fast(n,8.)
    q=(w.edge_map(z[0])*w.dx**2).ravel()[w.ids]
    p=(w.edge_map(z[1])*w.dx**2).ravel()[w.ids]
    V,T,s,theta=geometry(q,p)
    # Three internal versions of each edge with 4 wedges, original version with
    # 3 wedges replacing 1. Exterior angles drop out. Test total energy directly.
    spatial=(np.sqrt(q)*(6*np.pi-14*theta)).sum(axis=1)
    delta=14*V*T-spatial
    idx=np.argmin(abs(delta))
    def direct(i,split):
        old=np.vstack((np.zeros(3),EYE))
        alt=old.mean(axis=0)-.2*(old-old.mean(axis=0)) if split else old
        a=np.vstack((old,alt))
        masks=np.array([[j+4*((b>>j)&1) for j in range(4)] for b in range(1,16)])
        edges,ids=np.unique(np.sort(masks[:,PAIRS],axis=2).reshape(-1,2),axis=0,return_inverse=True)
        d=a[edges[:,1]]-a[edges[:,0]]
        y=np.diag(d@gram(q[i])@d.T)
        r=np.diag(d@gram(p[i])@d.T)
        ids=ids.reshape(-1,6)
        v,t,_,_=geometry(y[ids],r[ids])
        defects,_=deficits(ids,y)
        add=np.sqrt(y)@defects
        subtract=np.sqrt(q[i])@(2*np.pi-theta[i])
        return float(v@t-V[i]*T[i]-(add-subtract))
    test=direct(idx,False)
    flat=direct(idx,True)
    if abs(test-delta[idx])>1e-10 or abs(flat)>1e-10:raise ArithmeticError
    # Also test lower bound from the interior of a new tetrahedral patch.
    return dict(n=n,count=len(V),closest_delta=test,subdivision_delta=flat,
           worst_delta=delta[np.argmax(abs(delta))],min_abs_delta_per_new_volume=min(abs(delta)/(14*V)),
           eligible=int(sum(abs(delta)/(14*V)<.001)))

def tensor(web,k):
    # Two orthonormal transverse tensors at each nonzero lattice momentum.
    A=symbol(stencil(web),k)
    p=2*np.sin(k/2)
    P=np.exp(-.5j*(k[:,:,None]+k[:,None,:]))
    P[:,AX,AX]=1
    z=pack(P)
    A=z.conj()[:,:,None]*A*z[:,None,:]
    u=np.cross(p,EYE[abs(p).argmin(axis=1)])
    u/=np.linalg.norm(u,axis=1,keepdims=True)
    v=np.cross(p,u)
    v/=np.linalg.norm(v,axis=1,keepdims=True)
    def outer(a,b):return a[:,:,None]*b[:,None,:]
    t=np.stack((outer(u,u)-outer(v,v),outer(u,v)+outer(v,u)),axis=1)/np.sqrt(2)
    T=pack(t).swapaxes(1,2)
    M=np.einsum('mij,lji->ml',BASIS,BASIS)-np.outer(trace(BASIS),trace(BASIS))
    kin=T.swapaxes(1,2)@M@T
    kernel=-T.swapaxes(1,2)@M@A@T
    err=abs(kernel-kernel.conj().swapaxes(1,2)).max()
    values=np.linalg.eigvalsh(kernel)
    # Include the three coordinate variations in the test of closure.
    gauge=pack(2*sym(p[:,None,:,None]*EYE[None,:,None,:])).swapaxes(1,2)
    W=np.concatenate((T,gauge),axis=2)
    left=A@T
    residual=abs(left-W@np.linalg.pinv(W)@left).max()
    if values.min()<=0:raise ArithmeticError
    kin_error=abs(kin-np.eye(2)).max()
    speed=np.sqrt(values)/np.linalg.norm(k,axis=1)[:,None]
    return dict(samples=len(k),kinetic_error=kin_error,hermitian_error=err,closure=residual,
                min_speed=speed.min(),max_speed=speed.max(),
                max_split=(speed[:,1]-speed[:,0]).max(),lowest_squared_frequency=values.min())

def spectra():
    directions=np.array([[i,j,k] for i in range(-3,4) for j in range(-3,4)
                         for k in range(-3,4) if (i,j,k)>(0,0,0) and math.gcd(i,j,k)==1])
    directions=directions/np.linalg.norm(directions,axis=1)[:,None]
    ks=np.stack(np.meshgrid(*([2*np.pi*fftfreq(16)]*3),indexing='ij'),axis=-1).reshape(-1,3)[1:]
    out={}
    for w in (Aligned,Relaxed):
        out[w.__name__]=dict(lattice=tensor(w,ks),periods={n:tensor(w,directions*(2*np.pi/n)) for n in [8,16,32,64,128]})
    return out

def read(folder,n,per):
    return json.loads((folder/f'n{n}_s{per}.json').read_text())['rows']

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('folder',type=Path)
    folder=p.parse_args().folder
    out=output('audit')
    for n in (20,24):
        v=whole(n,np.load(folder/f'n{n}_s4_j0.npy'))
        print(v)
        write(out/f'integral{n}.json',v)
    a=read(folder,20,4)
    b=read(folder,20,8)
    c=read(folder,24,4)
    def peaks(rows):return np.array([max(x['angular'],x['energy'],x['momentum']) for x in rows])
    e=dict(halved_dt_max_abs_change=abs(peaks(a)-peaks(b)).max(),
           delta_at_t4=abs(peaks(a)[10]-peaks(b)[10]),spatial_change_at_t4=abs(peaks(a)[10]-peaks(c)[10]),
           n20_coverage=a[-1]['reach'],n24_coverage=c[-1]['reach'])
    print(e)
    write(out/'step.json',e)
    modes=spectra()
    write(out/'tensor.json',modes)
    for m,z in modes.items():
        print(m,z['lattice'])
        for i,r in z['periods'].items():print(i,r['samples'],r['min_speed'],r['max_speed'],r['max_split'])
