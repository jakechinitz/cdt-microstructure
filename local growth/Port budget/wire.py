"""Direct port simulation on a periodic transverse quotient. Distances and
the excitation vary along x. Every channel value is rounded before delivery."""
from messages import *
from types import SimpleNamespace
def block(g,n):
    stride=len(g.order)//2
    copies=n//3
    N=copies*stride
    r=g.order[:,0]
    old=np.tile(np.r_[r[:stride]],copies)
    old=np.r_[old,old+g.N]
    cell=np.tile(np.repeat(np.arange(copies),stride),2)
    parent=g.parent[old%g.N]
    a=np.stack(np.unravel_index(parent,(9,9,9)),axis=1)
    pos=g.pos[old]-a+a%3
    pos[:,0]+=cell*3
    send=g.links[old[N:]-g.N]
    delta=relative(g.parent[send]//81-a[N:,0,None],9)
    x=(a[N:,0,None]%3+delta)//3+cell[N:,None]
    links=(g.rep[send]+(x%copies)*stride).astype(int)
    rev=links.ravel().argsort(kind='stable').reshape(N,4)
    adj=np.vstack([rev//4+N,links])
    local=g.rep[old[adj]][:,:,None]==g.rep[g.adj[old]][:,None,:]
    assert (local.sum(2)==1).all()
    unit=displacement(g)[old[:,None],local.argmax(axis=2)]
    assert abs(relative(pos[adj,0]-pos[:,None,0],n)-(unit@np.linalg.inv(F.T))[:,:,0]).max()<1e-10
    return SimpleNamespace(n=n,N=N,links=links,rev=rev,adj=adj,pos=pos,rep=g.rep[old],old=old,cell=cell,
         w=g.w[old[N:]-g.N],vol=g.vol[old],factor=4*(n/L)**2/g.vol[old],
         unit=unit,allocation=copies,raw=g.raw[old]-a+a%3+3*cell[:,None]*[1,0,0])
def transport(g,h,old,new):
    C,b,roots,where,tree=hardware(g,h)
    i=roots[new.old];r=g.rep[i]
    a=old.N//old.allocation
    maps=(r%a+old.N*(r//a)+new.cell*a)
    delta=relative(h.pos[new.old]-g.pos[i],9)@F.T
    mask=np.zeros(2*h.N,bool);mask[where]=True
    z=np.flatnonzero(mask[new.old])
    span=new.N//new.allocation;steps=[]
    for dst,src in tree:
        parent=np.full(2*h.N,-1);parent[dst]=src
        d=np.flatnonzero(parent[new.old]>=0);rr=h.rep[parent[new.old[d]]]
        v=rr%span+new.N*(rr//span)+new.cell[d]*span
        assert (new.adj[d]==v[:,None]).any(1).all()
        steps.append((d,v))
    return C,b,maps,z,steps,delta
def simulate(t,n=45):
    meshes=[block(g,n) for g in t.mesh]
    hw=[transport(g,h,o,u) for g,h,o,u in zip(t.mesh,t.mesh[1:],meshes,meshes[1:])]
    return meshes,hw
def run(t,ms,hw,bits,pulse=False,budgeted=False,widths=.085,reference=None):
    g=ms[0];n=g.n
    omega=2*np.pi/L*np.sqrt(np.linalg.inv(G)[0,0])
    def comm(x):
        if bits==64:return x
        return x.astype(np.float32 if bits==32 else np.float16).astype(float)
    # Real initial data. The reference mode has the continuum initial phase.
    def initial(s):
        angle=2*np.pi*s.pos[:,0]/n
        return np.cos(angle),omega*np.sin(angle)
    q,p=initial(g)
    if pulse:q*=0;p*=0
    times=[0]+t.moves+[1.05];rounds=0;stats=[];worst=0
    modes=np.arange(1,51)
    weight=np.exp(-.5*(2*np.pi*widths*modes)**2);weight/=sum(weight)
    f=weight.copy() if pulse else np.array([1.+0j])
    v=f*0 if pulse else f*(-1j*omega)
    om=omega*modes if pulse else np.array([omega])
    def goal(g):
        theta=2*np.pi*g.pos[:,0,None]/n
        if pulse:return np.cos(theta*modes)
        return np.exp(1j*theta)
    def report(g,P):
        co=f if reference is None else reference(t_eval)
        y=(P@co).real
        err=np.sqrt(g.vol@(q-y)**2/sum(g.vol))
        # Packet uses initial continuum RMS. Wave uses instantaneous envelope.
        return float(err/(np.linalg.norm(weight)/np.sqrt(2) if pulse else abs(co[0])/np.sqrt(2)))
    for stage,(start,end) in enumerate(zip(times,times[1:])):
        g=ms[stage]
        if stage:
            q,p=dispatch(ms[stage-1],g,np.stack([q,p]),hw[stage-1],comm)
        count=round((end-start)/.005*n/9)
        extra=49+len(hw[stage][-2]) if stage<4 else 0
        m=count-(extra+1 if budgeted else 0)
        if budgeted and stage==0:m-=1
        if budgeted and stage==4:m=count
        dt=(end-start)/m
        rounds+=m+1+extra
        timeslot=np.linspace(start,end,m+1);a=t.a(timeslot);b=t.a(timeslot[:-1]+dt/2)
        P=goal(g)
        def lapw(q):
            sent=comm(q)
            z=(sent[g.links]-sent[g.N:,None])*g.w
            return g.factor*np.r_[-z.ravel()[g.rev].sum(1),z.sum(1)]
        if pulse and stage==0:
            q=(P@f).real
        t_eval=start
        err0=report(g,P)
        force=lapw(q)
        for j in range(m):
            p+=.5*dt*a[j]*force
            v-=.5*dt*a[j]*om**2*f
            q+=dt*p/b[j]**3;f+=dt*v/b[j]**3
            force=lapw(q)
            p+=.5*dt*a[j+1]*force;v-=.5*dt*a[j+1]*om**2*f
            t_eval=timeslot[j+1]
            if j%10==0 or j+1==m:worst=max(worst,report(g,P))
        worst=max(worst,err0)
        stats.append(dict(stage=stage,steps=m,split_cost=extra,dt=dt,pre=err0,end=report(g,P)))
    return dict(n=n,bits=bits,pulse=pulse,width=widths,budgeted=budgeted,rounds=rounds,peak=worst,end=stats[-1]['end'],stages=stats)
if __name__=='__main__':
    out=folder('wire');t=Moment(kind='delta')
    save(out/'checks.json',gates(t))
    ms,hw=simulate(t)
    for arg in [(64,False,False),(64,False,True),(32,False,True),(16,False,True),(32,True,True)]:
        y=run(t,ms,hw,*arg);print(arg,y['rounds'],y['peak'],y['end'],flush=True)
        if np.isfinite(y['end']):save(out/('_'.join(map(str,arg))+'.json'),y)
