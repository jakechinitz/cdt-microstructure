"""Emulate packets on the actual graph by unrolling the incoming tree at each receiver.
All interior values are quantized before they travel to the next receiver.
This trades repeated arithmetic for bounded memory on the laptop."""
from geometry import *
@njit(inline='always')
def q28(x):
    # nearest 28-bit float, i.e. IEEE single with 4 mantissa bits zero
    u=np.float32(x).view(np.uint32)
    return np.uint32((u+8)&0xfffffff0).view(np.float32)
@njit(parallel=True)
def receive(adj,pos,x,n,ridge):
    out=np.empty((len(adj),2,3))
    for i in prange(len(adj)):
        # packet slots. First moment 0..2, symmetric quadratic 3..8,
        # two field sums 9,10 and paired first moments 11..16
        Q=np.empty(161,np.int32);prev=np.empty(161,np.int32)
        Q[0]=i;prev[0]=-1;end=1
        for j in range(53):
            for b in adj[Q[j]]:
                if j==0 or b!=Q[prev[j]]:
                    Q[end]=b;prev[end]=j;end+=1
        buf=np.zeros((53,17));d=np.empty(3)
        for j in range(160,0,-1):
            u=Q[j];a=prev[j];v=Q[a]
            count=1 if j>=53 else (4 if j>=17 else (13 if j>=5 else 40))
            for l in range(3):
                t=pos[u,l]-pos[v,l];d[l]=t-n*round(t/n)
            if j>=53:
                for p in range(2):
                    s=float(q28(x[p,u]));buf[a,9+p]+=s
                    for l in range(3):buf[a,11+2*l+p]+=d[l]*s
                k=3
                for l in range(3):
                    buf[a,l]+=d[l]
                    for b in range(l,3):
                        buf[a,k]+=d[l]*d[b];k+=1
            else:
                for p in range(2):buf[j,9+p]+=x[p,u]
                for k in range(17):buf[j,k]=q28(buf[j,k])
                k=3
                for l in range(3):
                    buf[a,l]+=buf[j,l]+d[l]*count
                    for b in range(l,3):
                        buf[a,k]+=buf[j,k]+d[l]*buf[j,b]+d[b]*buf[j,l]+d[l]*d[b]*count
                        k+=1
                for p in range(2):
                    s=buf[j,9+p];buf[a,9+p]+=s
                    for l in range(3):buf[a,11+2*l+p]+=buf[j,11+2*l+p]+d[l]*s
        C=np.empty((3,5));k=3
        for l in range(3):
            for b in range(l,3):
                C[b,l]=C[l,b]=buf[0,k];k+=1
            C[l,l]+=ridge
            for p in range(2):C[l,p+3]=buf[0,11+2*l+p]-buf[0,l]*x[p,i]
        for j in range(3):
            t=1./C[j,j]
            for l in range(5):C[j,l]*=t
            for p in range(3):
                if p!=j:
                    t=C[p,j]
                    for l in range(5):C[p,l]-=C[j,l]*t
        for p in range(2):
            for j in range(3):out[i,p,j]=np.float32(C[j,p+3])
    return out
def unit():
    rng=np.random.default_rng(193)
    g=Update(coeff())(np.zeros((15,)*3,bool),(14,0,131072))
    m=list(fronts(15,1204,'seed'))[1]
    op=Update(coeff());op(np.zeros_like(m),(14,0,131072))
    for z in (g,op(m,(14,0,131072))):
        x=rng.normal(size=(2,len(z.pos)))
        a=gradients(z.adj,z.pos,x,15,4.)
        b=receive(z.adj,z.pos,x,15,4.)
        err=np.linalg.norm(a-b)/np.linalg.norm(a)
        print('relative packet error',err,flush=True)
        assert err<2e-5
if __name__=='__main__':unit()
