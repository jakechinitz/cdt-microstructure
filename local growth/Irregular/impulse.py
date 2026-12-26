"""For each isolated input perturbation, compute the volume norm after transfer.
Also verify the largest column by independently executing engine.shift."""
from engine import *
@njit
def columns(adj,p,pos,own,mass,n,ridge=.03):
    # enumerate walks, group identical endpoints before squaring coefficients
    first=np.full(len(adj),-1,np.int32)
    link=np.empty(len(own),np.int32)
    for i,u in enumerate(own):
        link[i]=first[u];first[u]=i
    norm=np.zeros(len(adj))
    maxrow=0.;maxentry=0.;bias=0.
    lookup=np.full(len(adj),-1,np.int32)
    for u in range(len(adj)):
        Q=np.empty(161,np.int32);back=np.empty(161,np.int32)
        Q[0]=u;back[0]=-1;end=1
        for j in range(53):
            for b in adj[Q[j]]:
                if b!=back[j]:
                    back[end]=Q[j];Q[end]=b;end+=1
        ids=np.empty(161,np.int32);ids[0]=u;lookup[u]=0;cnt=1
        C=np.eye(3)*ridge
        rhs=np.zeros((3,161))
        for i in range(1,161):
            v=Q[i]
            if lookup[v]<0:ids[cnt]=v;lookup[v]=cnt;cnt+=1
            for j in range(3):
                d=p[v,j]-p[u,j];d-=n*round(d/n)
                rhs[j,lookup[v]]+=d;rhs[j,0]-=d
                for k in range(3):
                    e=p[v,k]-p[u,k];C[j,k]+=d*(e-n*round(e/n))
        R=np.linalg.inv(C)@rhs
        i=first[u]
        while i>=0:
            s=0.;r=0.
            for j in range(cnt):
                a=1. if j==0 else 0.
                for k in range(3):
                    e=pos[i,k]-p[u,k];a+=R[k,j]*(e-n*round(e/n))
                norm[ids[j]]+=a*a*mass[i]
                s+=abs(a);r+=a;maxentry=max(maxentry,abs(a))
            maxrow=max(maxrow,s);bias=max(bias,abs(r-1.))
            i=link[i]
        for j in range(cnt):lookup[ids[j]]=-1
    return norm,maxrow,maxentry,bias
def evaluate(n,seed,rule,ridge=.03):
    config=(24,3,5)
    a=prepare(np.zeros((n,)*3,bool),config)
    rows=[]
    for m in fronts(n,seed,rule):
        b=prepare(m,config)
        base=a.anchor[b.parent]+b.sub*a.mask.ravel()[b.parent]
        norm,r,z,bias=columns(a.adj,a.pos,b.pos,np.r_[base,base+a.N],b.vol,n,ridge)
        gain=np.sqrt(norm/a.vol);idx=gain.argmax()
        x=np.zeros((2,2*a.N));x[0,idx]=1.
        y=shift(x,gradients(a.adj,a.pos,x,n,ridge),a.pos,b.pos,a.anchor,a.mask.ravel(),b.parent,b.sub,n,a.N,b.N)
        check=np.sqrt(b.vol@(y[0]**2)/a.vol[idx])
        assert abs(check-gain[idx])<1e-10 and bias<1e-10
        d=dict(inputs=len(gain),peak=gain[idx],peak_at=idx,direct=check,p99=np.quantile(gain,.99),max_l1=r,max_entry=z,dc_error=bias)
        print(rule,d,flush=True);rows.append(d);a=b
    return rows
if __name__=='__main__':
    o=result('impulses')
    for rule in ['threshold','seed']:
        save(o/(rule+'.json'),evaluate(15,1201,rule))
