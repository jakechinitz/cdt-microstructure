"""Rate adjustment on unseen centers. Distinguish inverse wiring and state recovery."""
from ring import *
def adjust(a,b,target_energy,target_momentum):
    x=b['p'].copy()
    inner=~b['bdy'];unit=b['q'][inner]
    mat=b['M'][:,inner].multiply(unit).tocsr()/a['vol']
    for j in range(8):
        E,d=b['energy'](x,True)
        f=(E-target_energy)/a['vol']
        m=(b['M']@x-target_momentum)/a['vol']
        err=max(abs(f).max(),abs(m).max())
        if j==0:initial=err
        if err<1e-6 or j==7:break
        A=vstack((mat,d[:,inner].multiply(unit)/a['vol']),format='csr')
        sol=lsmr(A,-np.r_[m,f],damp=.0005,atol=1.e-10,btol=1.e-10,maxiter=700)[0]
        x[inner]+=unit*sol
    return x,dict(initial=initial,final=err,energy=abs(f).max(),momentum=abs(m).max(),
                  peak_change=abs((x-b['p'])[inner]/unit).max())
def tryone(r,z,center):
    a=assemble(r,z,center,False)
    b=assemble(r,z,center,True)
    ea=a['energy'](a['p']);ma=a['M']@a['p']
    x,result=adjust(a,b,ea,ma)
    # Independent cross-check from a fresh assembly and unchanged exterior.
    eb=b['energy'](x);mb=b['M']@x
    check(np.array_equal(x[b['bdy']],b['p'][b['bdy']]),'outside velocity')
    check(np.array_equal(a['edges'][a['bdy']],b['edges'][b['bdy']]),'boundary')
    # Retain shared edges. For the missing diagonal use the same interpolated
    # geometry and rate rule as in forward preparation. Inverse fit is optional.
    def keys(m):return [tuple(t) for t in m['edges']]
    ix=dict(zip(keys(b),x))
    reverse=a.copy()
    reverse['p']=np.array([ix.get(e,p) for e,p in zip(keys(a),a['p'])])
    y,back=adjust(b,reverse,eb,mb)
    result.update(center=center,inverse_fit=back['final'],rate_return_error=abs((y-a['p'])/a['q']).max(),
                  changed_rates=int(sum(abs((x-b['p'])/b['q'])>1e-9)),net_energy_delta=abs((eb-ea).sum())/a['vol'])
    return result

if __name__=='__main__':
    out=folder/('validation_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out.mkdir()
    print(out,flush=True)
    choices=np.random.default_rng(5103).uniform(size=(8,3))
    for n in (20,24):
        z=np.load(folder.parent/'Readiness'/'crossing_20261225_214437_058954'/f'n{n}_s4_j0.npy')
        results=[]
        for c in choices:
            result=tryone(2,z,(n*c).astype(int).tolist())
            print(n,result['center'],result['final'],result['rate_return_error'],flush=True)
            results.append(result)
        write(out/f'n{n}.json',results)
