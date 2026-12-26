"""Memory-bounded layout of engine.prepare. Same stencil and precision."""
import engine as eng
from engine import *
@njit
def reverse(adj,w,N):
    used=np.zeros(N,np.int32)
    for i in range(N):
        for a in range(4):
            j=adj[N+i,a]
            b=used[j]
            assert b<4
            adj[j,b]=N+i;w[j,b]=w[N+i,a];used[j]+=1
    assert used.min()==4
@njit
def edges(pos,J,n,N,F):
    out=np.zeros((N,4,3))
    for i in range(N):
        for a in range(4):
            for j in range(3):
                dx=(pos[J[i,a],j]-pos[i+N,j]+n/2)%n-n/2
                for d in range(3):out[i,a,d]+=dx*F[d,j]
    return out
def slim(m,settings):
    n=len(m);ids=np.arange(n**3,dtype=np.int32).reshape(m.shape)
    mask=m.ravel();counts=1+26*mask.astype(np.int32)
    off=np.cumsum(counts,dtype=np.int32)-counts;N=int(counts.sum())
    parent=np.repeat(ids.ravel(),counts);sub=np.arange(N,dtype=np.int32)-off[parent]
    adj=np.full((N*2,4),-1,np.int32);J=adj[N:]
    def fill(p,q,items):
        if not len(p):return
        a,k,b=np.asarray(items,np.int32).T
        J[p[:,None]+a,k]=q[:,None]+b
    fine=off[mask];fill(fine,fine,common);J[off[~mask],0]=off[~mask]
    for i,(port,plus,minus) in enumerate(cross):
        j=np.roll(ids,-1,i).ravel()
        J[off+port[0]*mask,port[1]]=off[j]
        both=mask&mask[j]
        fill(off[both],off[j[both]],plus);fill(off[j[both]],off[both],minus)
        for d,y in enumerate([off[mask&~mask[j]],off[j[~mask&mask[j]]]]):fill(y,y,caps[i][d])
    assert J.min()>=0 and np.all(np.diff(np.sort(J,axis=1),axis=1)>0)
    pos=np.empty((N*2,3));h=np.where(mask[parent],1/3,1.)
    W=np.empty((N*2,4));w=W[N:]
    for j in range(3):
        xyz=(parent//(n**(2-j)))%n
        pos[:N,j]=xyz+A[sub,j]/3
        pos[N:,j]=xyz+(B[sub,j]+.25)*h
    for a in range(4):w[:,a]=np.maximum(h,h[J[:,a]])
    D=np.eye(3)
    if m.any() and not m.all():
        steps,loops,width=settings
        e=edges(pos,J,n,N,F)
        for l in range(loops+1):
            c=relax(J,e,w,steps)
            r=c[J]
            r+=e;r-=c[N:,None,:]
            U=energy(r,w,J,parent,n**3)
            if l==loops:break
            adjust(r,w,J,parent,smooth(U,n,width)-np.eye(3))
            del r,c
        D=U.mean(0)
        del e,r,U
        pos+=c@np.linalg.inv(F.T)
        del c
    reverse(adj,W,N)
    vol=np.tile(h**3,2)
    return SimpleNamespace(n=n,N=N,adj=adj,w=W,vol=vol,pos=pos,D=D,factor=4*(n/L)**2/vol,
                anchor=off,parent=parent,sub=sub,mask=m)
def check():
    for m in [np.zeros((9,)*3,bool),*fronts(9,931,'threshold'),*fronts(9,931,'seed')]:
        args=(24,3,5)
        a=eng.prepare(m,args);b=slim(m,args)
        for k in vars(a):
            assert np.allclose(getattr(a,k),getattr(b,k),rtol=0,atol=1e-11),k
    print('layout checked on nine masks')
if __name__=='__main__':
    check()
    eng.prepare=slim
    out=result('resolution')
    for arg in sys.argv[1:]:
        n=int(arg)
        d=test(n,1201,'threshold',(24,3,5),[1,-1,0],fast=True)
        save(out/f'n{n}.json',d)
