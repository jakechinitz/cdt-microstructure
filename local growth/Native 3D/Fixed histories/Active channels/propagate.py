"""Time-disordered backgrounds, Bloch twists only across the spatial boundaries."""
from patches import *
def evolution(L,plans,k,phase):
    pr,d,steps=plans
    op=np.eye(3)+(phase-1)*pr
    fac=np.exp(1j*(d@k.T))
    trans=np.exp(-1j*(dirs@k.T))
    xyz=np.indices((L,)*3).reshape(3,-1).T
    src,dest=[flat(xyz[:,None,:]+s*basis[None,:,:3],L)*4+np.arange(4) for s in (-1,1)]
    adj=op.conj().transpose(0,2,1)
    def step(f,t,rev=False):
        idx,codes=steps[t]
        if rev:g=(f[dest]*trans.conj()).reshape(f.shape)
        else:g=(S@f.reshape(L**3,4,-1)).reshape(f.shape)
        if len(codes):
            tmp=g[idx]
            tmp[:,0]*=fac[codes]
            tmp=(adj if rev else op)[codes]@tmp
            tmp[:,0]*=fac[codes].conj()
            g[idx]=tmp
        if rev:return (S.conj().T@g.reshape(L**3,4,-1)).reshape(f.shape)
        return (g[src]*trans).reshape(f.shape)
    return step
def inverse_test():
    L=6;T=64
    rng=np.random.default_rng(910)
    k=rng.normal(size=(3,3))
    st=evolution(L,plan(L,T,schedule(L,T,787)),k,1j)
    f=rng.normal(size=(4*L**3,3))+1j*rng.normal(size=(4*L**3,3))
    f/=np.linalg.norm(f,axis=0)
    for t in range(T):g=st(g if t else f,t)
    for t in reversed(range(T)):g=st(g,t,True)
    err=float(np.linalg.norm(g-f,axis=0).max())
    assert err<1e-10
    return err
def observe(L,T,seed,attempt,angle):
    sched=schedule(L,T,seed,attempt)
    plans=plan(L,T,sched)
    mag=np.array([.2,.1,.05,.025])
    vec=np.array([[1.,0,0],[1,1,1],[1,-2,3]])
    vec/=np.linalg.norm(vec,axis=1)[:,None]
    V=np.repeat(vec,2,axis=0)
    # Both branches. One period is about 6*pi/k ticks.
    h=np.repeat(mag,len(V))
    k=np.tile(V,(len(mag),1))*h[:,None]
    sg=np.tile([1,-1],len(k)//2)
    modes=[];bare=[]
    for v,a,b in zip(k,h,sg):
        w,U=np.linalg.eig(np.diag(np.exp(-1j*dirs@v))@S)
        idx=np.argmin(abs(np.angle(w)+b*a/3))
        modes.append(U[:,idx])
        bare.append(-np.angle(w[idx])/(a*b))
    modes=np.array(modes).T
    st=evolution(L,plans,k,np.exp(1j*angle*np.pi))
    f=np.tile(modes,(L**3,1))
    amp=[np.ones(len(k),complex)];rows=[];err=0.
    for t in range(T):
        f=st(f,t)
        m=f.reshape(-1,4,len(k)).mean(axis=0)
        amp.append((m*modes.conj()).sum(axis=0))
        if (t+1) in [T//8,T//4,T//2,T]:
            err=max(err,float(abs((abs(f)**2).sum(axis=0)/L**3-1).max()))
            phase=np.unwrap(np.angle(amp),axis=0)[-1]
            for j in range(len(k)):
                if abs((t+1)*h[j]-T*mag[-1])<1e-7:
                    rows.append(dict(L=L,seed=seed,attempt=attempt,phase_pi=angle,patches=len(sched[0]),density=len(sched[0])/(T*L**3),ticks=t+1,k=h[j],direction=j//2%3,sign=sg[j],speed=-phase[j]/((t+1)*h[j]*sg[j]),clean=bare[j],loss=1-abs(amp[-1][j])**2,nonuniform=1-sum(abs(m[:,j])**2),norm_error=err))
    assert err<1e-10
    print(L,seed,attempt,angle,len(sched[0]),[(round(np.mean([x['loss'] for x in rows if x['k']==a]),7),round(np.mean([x['speed'] for x in rows if x['k']==a]),7)) for a in mag],flush=True)
    return rows
if __name__=='__main__':
    folder=outfolder('wave')
    print(folder,flush=True)
    err=inverse_test()
    print('generic roundtrip',err,flush=True)
    (folder/'recovery.txt').open('x').write(str(err))
    for L in (6,8,10):
        for seed in (814,923):
            for attempt,phase in ([(1,.5),(.04,.5),(1,1),(1,-.5),(0,.5)] if L==6 else [(1,.5)]):
                rows=observe(L,768,seed,attempt,phase)
                writecsv(folder/f'w{L}_{seed}_{attempt}_{phase}.csv',rows)
