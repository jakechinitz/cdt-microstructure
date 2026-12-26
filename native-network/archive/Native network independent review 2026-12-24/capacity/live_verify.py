"""Verify small probabilities via the unsymmetrized integer incidence operator."""
from live_sim import *
def test(mode):
    apply,start,idx,E,S,R,L,A,edges,groups=construct(other=mode)
    d=np.load('live_masks.npz')
    mass=d['mult'].copy();m=len(mass)
    first=2*mass.copy();first[-1]=1
    first[groups[0][0]]=2
    assert groups[0][1]==2 and d['roots'][groups[0][0]]==N-1-(1<<20)
    ext=[2]
    for (q,n) in groups[1:]:
        ext.extend([n//2,n])
        i=int((N-1)^d['roots'][q]).bit_length()-1
        a,b=roles[i]
        if a!=1 and b!=0:ext.append(n//2)
    if mode=='all_second':
        for a,n in groups[1:]:
            for b,t in groups[1:]:
                if b>a:ext.append(n*t//2)
                if b==a and n>2:ext.append(n//2*(n//2-1))
    sizes=np.concatenate([first,np.array(ext),*[mass[1:]*n for q,n in groups]])
    assert len(sizes)==len(E)
    spmat=sp.block_diag([L,sp.csr_matrix((len(ext),)*2),*[A]*5],format='coo')
    # Matrix acts on per-configuration amplitudes, with integer multiplicities.
    u,v,w=map(np.array,zip(*edges))
    a=np.r_[spmat.row,u,v].astype('i');b=np.r_[spmat.col,v,u].astype('i')
    values=np.r_[spmat.data,w,w]*np.sqrt(sizes[b]/sizes[a])
    assert abs(values-values.round()).max()<1e-12
    mat=sp.csr_matrix((values.round().astype(np.longdouble),(a,b)),shape=spmat.shape)
    maxrow=int(mat.sum(axis=1).max())
    del a,b,spmat,values
    x=np.longdouble('0.044')
    f=start.astype(np.longdouble);y=f.copy()
    for k in range(1,65):
        f=(mat@f)*(x/k)
        y+=(-1 if k%4 in (1,2) else 1)*f
    p=sizes*y**2
    def val(z):return '%.14g'%float(z)
    print('max microscopic degree',maxrow,'Taylor order 64 norm tail <=',val((x*maxrow)**65/np.longdouble(str(factorial(65)))))
    print('sum',val(sum(p)),'closed up',val(sum(p[idx[1+R:-1]])),'down',val(p[idx[-1]]),'active up',val(sum(p[S>20])),'down',val(sum(p[S<20])))
    if mode=='strict':
        assert abs(p[idx[1+R:-1]].sum()/4.513424049667454e-68-1)<1e-12
        assert abs(p[S>20].sum()/7.28791473693768e-5-1)<1e-12
    else:
        a=start.copy();z=a.copy()
        for k in range(1,51):
            a=apply(a)*(.044/k)
            z+=(-1 if k%4 in (1,2) else 1)*a
        assert abs(p[idx[1+R:-1]].sum()/(z[idx[1+R:-1]]**2).sum()-1)<1e-12
        assert abs(p[S>20].sum()/(z[S>20]**2).sum()-1)<1e-12
if __name__=='__main__':
    from math import factorial
    par=argparse.ArgumentParser();par.add_argument('--all-second',action='store_true')
    test('all_second' if par.parse_args().all_second else 'strict')
