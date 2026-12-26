from screen import *
import local_run
@njit(parallel=True)
def relax(x,y,w,adj,m,target):
    for i in prange(len(m)):
        for k in range(2):
            s=0.
            for j in range(4):s+=w[i,j]*(x[k,adj[i,j]]-x[k,i])
            y[k,i]=x[k,i]+(target[k,i]+s/m[i])/160.
def correction(g,z,op,m,style):
    b,y=transfer(g,z,op,m,'live')
    owner=g.anchor[b.parent]+b.sub*g.mask.ravel()[b.parent]
    scale=4*(b.n/box)**2
    x=np.array([np.cbrt(y[0]),y[1]])
    q=np.array([lap(g,np.cbrt(z[0])),lap(g,z[1])])/scale
    target=np.ascontiguousarray(q[:,np.r_[owner,owner+g.N]])
    old=np.empty_like(x)
    for j in range(32):
        relax(x,old,b.w,b.adj,b.vol,target);x,old=old,x
    y[0]=x[0]**3;y[1]=x[1]
    return b,y
if __name__=='__main__':
    local_run.transfer=correction
    o=dest('match')
    ref=np.load(folder/'screen_20261226_140202_342544/wave.npz')['ref']
    for n,key,vac in [(9,1281,0),(15,1281,3),(21,1282,3),(29,1283,3)]:
        d=solve(n,key,vac,3,ref=ref if vac else None,style='match',trace=True)
        write(o/(f'n{n}.json'),d);print(n,assess(d),flush=True)
