"""Local relaxation of positions and conductance, with an external diagnostic."""
from topology import *
from numba import njit
@njit
def relax(j,e,w,steps):
    N=len(j)
    c=np.zeros((N*2,3));V=np.zeros(N*2)
    for i in range(N):
        for a in range(4):
            V[N+i]+=w[i,a];V[j[i,a]]+=w[i,a]
    for step in range(steps):
        # red-black overrelaxed averaging on actual links
        gain=1.0 if step<2 else 1.67
        sm=np.zeros((N,3))
        for i in range(N):
            for d in range(3):
                v=0.
                for a in range(4):
                    z=j[i,a];v+=w[i,a]*(c[z,d]+e[i,a,d])
                c[N+i,d]+=gain*(v/V[N+i]-c[N+i,d])
                for a in range(4):sm[j[i,a],d]+=w[i,a]*(c[N+i,d]-e[i,a,d])
        for i in range(N):
            for d in range(3):c[i,d]+=gain*(sm[i,d]/V[i]-c[i,d])
    return c
def smooth(x,n,k):
    a=x.reshape((n,)*3+(-1,))
    for _ in range(k):
        for i in range(3):a=(2*a+np.roll(a,1,i)+np.roll(a,-1,i))/4
    return a.reshape(x.shape)
@njit
def energy(r,w,J,parent,size):
    U=np.zeros((size,3,3))
    for i in range(len(J)):
        for k in range(4):
            a=parent[i];b=parent[J[i,k]]
            for l in range(3):
                for j in range(3):
                    v=r[i,k,l]*r[i,k,j]*w[i,k]
                    U[a,l,j]+=v;U[b,l,j]+=v
    return U
@njit
def adjust(r,w,J,parent,dev):
    for i in range(len(J)):
        for k in range(4):
            a=parent[i];b=parent[J[i,k]]
            q=0.;norm=0.
            for l in range(3):
                norm+=r[i,k,l]**2
                for j in range(3):
                    q+=r[i,k,l]*r[i,k,j]*(dev[a,l,j]+dev[b,l,j])*.5
            w[i,k]*=np.exp(max(-.4,min(.4,-1.1*q/max(.001,norm))))
def calc(g,steps=24,loops=0,width=2):
    n=g.n;N=g.N
    e=((g.x[g.links]-g.y[:,None,:]+n/2)%n-n/2)@F.T
    w=g.w.copy();J=g.links
    for l in range(loops+1):
        c=relax(J,e,w,steps)
        r=e+c[J]-c[N:,None,:]
        d=r.reshape(-1,3)
        D=d.T@(d*w.reshape(-1,1))*2/n**3
        if l==loops:break
        # local strain energy tensor, shared equally with parents at both ends
        block=energy(r,w,J,g.parent,n**3)
        dev=smooth(block,n,width)-np.eye(3)
        # first variation estimate, local relaxation
        adjust(r,w,J,g.parent,dev)
    return D,c,w
if __name__=='__main__':
    p=result('stat')
    data=[]
    for rule in ['periodic','seed','threshold']:
        for i,m in enumerate(fronts(9,931,rule)):
            g=Mesh(m)
            for loops in [0,2,4]:
                D,c,w=calc(g,loops=loops)
                print(rule,i,loops,np.round(np.linalg.eigvalsh(D),4),round(w.max(),2),flush=True)
                data.append(dict(rule=rule,i=i,loops=loops,D=D.tolist(),w_max=w.max()))
    save(p/'data.json',data)
