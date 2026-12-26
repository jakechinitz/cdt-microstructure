from screen import *
import match
@njit(parallel=True)
def one(x,old,total,adj,w,m,target,j,N):
    for i in prange(len(m)):
        for k in range(2):
            s=0.
            for a in range(4):s+=w[i,a]*(x[k,adj[i,a]]-x[k,i])
            y=x[k,i]+2*(target[k,i]+s/m[i])/198.
            if j>1:y=2*y-old[k,i]
            old[k,i]=y;total[k,i]+=2*(N-j)*y
def corrected(g,z,op,m,style):
    b,y=transfer(g,z,op,m,'live')
    owner=g.anchor[b.parent]+b.sub*g.mask.ravel()[b.parent]
    scale=4*(b.n/box)**2
    x=np.array([np.cbrt(y[0]),y[1]])
    q=np.array([lap(g,np.cbrt(z[0])),lap(g,z[1])])/scale
    target=np.ascontiguousarray(q[:,np.r_[owner,owner+g.N]])
    old=np.zeros_like(x);N=33;total=x*N
    for j in range(1,N):
        one(x,old,total,b.adj,b.w,b.vol,target,j,N);x,old=old,x
    total/=N*N
    y[0]=total[0]**3;y[1]=total[1]
    return b,y
if __name__=='__main__':
    o=dest('accel')
    ref=np.load(folder/'screen_20261226_140202_342544/wave.npz')['ref']
    for n,key,style in [(15,1281,'accel'),(29,1283,'accel'),(30,1284,'accel'),(30,1284,'live')]:
        match.local_run.transfer=corrected if style=='accel' else transfer
        d=solve(n,key,3,3,ref=ref,style=style,trace=True)
        write(o/(style+str(n)+'.json'),d);print(n,assess(d),flush=True)
