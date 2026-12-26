from counts import *
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
spec=root.parent/'screen_20261226_140202_342544'/'wave.npz'
omega=4*np.pi/3
def start(x):
    angle=2*np.pi*(x[:,0]-x[:,1])
    return np.array([np.cos(angle),omega*np.sin(angle)])
def fitted(tree,x,z,y):
    out=np.empty((2,len(y)))
    for offset in range(0,len(y),8192):
        t=y[offset:offset+8192];dist,j=tree.query(t,28)
        dx=x[j]-t[:,None,:];dx-=np.rint(dx)
        a,b,c=np.moveaxis(dx/dist[:,-1,None,None],2,0)
        P=np.stack((np.ones_like(a),a,b,c,a*a,b*b,c*c,a*b,a*c,b*c),axis=2)
        PT=P.transpose(0,2,1)
        H=PT@P
        H[:,4:,4:]+=np.eye(6)*1.e-8
        D=PT@z[:,j].transpose(1,2,0)
        out[:,offset:offset+len(t)]=np.linalg.solve(H,D)[:,0,:].T
    return out
def labels(k):
    w,off,N=layout(k)
    return np.tile(np.repeat(np.arange(len(w)),w**3),2)
def remap(k,new,x,z):
    a=labels(k);b=labels(new)
    y=pos(new)%1
    change=k.ravel()!=new.ravel()
    ia=change[a];ib=change[b]
    out=np.empty((2,len(b)));out[:,~ib]=z[:,~ia]
    out[:,ib]=fitted(cKDTree(x,boxsize=1.),x,z,y[ib])
    ratio=(k.ravel()/new.ravel())**3
    out[1,ib]*=ratio[b[ib]]
    missing=np.bincount(a,z[1])-np.bincount(b,out[1])
    out[1,ib]+=(missing/np.bincount(b))[b[ib]]
    return y,out
def step(z,G,h,C):
    q,p=z
    for _ in range(2):
        p+=h*.5*C*sum(q[G[:,i]]-q for i in range(4))
        if _==0:q+=h*p
def read(z,x,G,C,ref):
    q,p=z
    y=map_coordinates(ref,x.T*len(ref),order=3,mode='grid-wrap')
    E=(np.sum(p*p)+.5*C*sum(np.sum((q[G[:,i]]-q)**2) for i in range(4)))/2
    return dict(error=np.linalg.norm(y-q)/np.linalg.norm(y),meanp=p.mean(),energy=E,peak=np.max(abs(q)))
def actual(m,k0,T,ref,uniform=False):
    data,hist=run(m,k0,T=T,start='uniform' if uniform else 'mixed')
    k=hist[0];x=pos(k)%1;z=start(x);G=both(mesh(k))
    C=4*(m*2*k0/3)**2
    t0=__import__('time').perf_counter();rows=[];moves=0
    for i,new in enumerate(hist):
        if i:step(z,G,.01,C)
        if np.any(new!=k):
            x,z=remap(k,new,x,z);k=new;G=both(mesh(k));moves+=1
        if i%25==0:
            row=read(z,x,G,C,ref[i//25,2]);row.update(t=i/100,sites=len(G),moves=moves,seconds=__import__('time').perf_counter()-t0)
            rows.append(row);print(k0,row,flush=True)
    return dict(m=m,k0=k0,T=T,rows=rows)
if __name__=='__main__':
    o=dest('moving');ref=np.load(spec)['ref']
    for k,T in [(2,1.25),(3,1.)]:save(o/f'k{k}.json',actual(4,k,T,ref))
