"""Exploratory check after the net mismatch in three endpoint cases.
Keep the same individual limit. Add the integrated mismatch to the fit."""
from finalcheck import *
def combined(z,center,L=.5,vac=3):
    a=assemble(2,z,center,False,L=L,vac=vac)
    b=assemble(2,z,center,True,L=L,vac=vac)
    ref=a['energy'](a['p']);ma=a['M']@a['p']
    inner=~b['bdy'];unit=b['q'][inner]
    x=b['p'].copy();V=a['vol']
    mat=b['M'][:,inner].multiply(unit).tocsr()/V
    steps=[]
    for j in range(8):
        E,J=b['energy'](x,True)
        f=(E-ref)/V
        m=(b['M']@x-ma)/V
        jac=J[:,inner].multiply(unit).tocsr()/V
        steps.append(dict(energy=abs(f).max(),momentum=abs(m).max(),net=abs(f.sum())))
        if j==7 or max(steps[-1].values())<1e-6:break
        op=vstack([mat,jac,csr_matrix(jac.sum(axis=0))],format='csr')
        correction=lsmr(op,-np.r_[m,f,f.sum()],damp=.0005,atol=1e-10,btol=1e-10,maxiter=700)[0]
        x[inner]+=unit*correction
    return dict(center=center,worst=max(steps[-1].values()),steps=steps,max_adjustment=abs((x-b['p'])/b['q']).max())
if __name__=='__main__':
    src=folder/'control_20261225_220501_886297'
    out=folder/('net_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out.mkdir()
    print(out,flush=True)
    from scipy.sparse import csr_matrix
    extra=np.random.default_rng(10365).integers(0,21,(4,3)).tolist()
    for p in (1,0):
        z=np.load(src/f'n21_p{p}_s1_L3.npy')[:2]
        results=[]
        for c in centers+extra:
            r=combined(z,c)
            results.append(r)
            print(p,c,r['worst'],r['max_adjustment'],flush=True)
        write(out/f'p{p}.json',results)
