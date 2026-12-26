"""Independent timing, metric and history controls. No changes to generated data."""
from birth_certificate import *
def family(a,z):
    rows=[]
    for dx in [-300,0,300]:
        Z=z.copy()
        Z[50,0]+=dx
        C=c[960:]
        assert np.all(-sign[960:].astype(int)*exactdet(Z[C[:,1:]]-Z[C[:,0,None]])>0)
        L=getlength(a,Z/N*frame)
        V,G,T=a.calc(L)
        print('apex shift',dx/N,'action',V,'max eq',max(abs(G[a.inner])),'max absolute turn',max(abs(T)))
        assert max(abs(G))<1e-8 and max(abs(T))<1e-8
        rows.append(L)
    d=abs(rows[0]-rows[2])
    assert max(d)>0. and max(np.delete(d,a.rad))==0
    print('largest radial squared length difference',max(d))
    # No invariant channel weight follows from the common boundary. Demonstrate
    # reversible blocks with identical action phase and distinct mixing strength.
    for angle in [0,.3,.9]:
        J=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
        assert np.allclose(J.T@J,np.eye(2))
        print('illustrative mixing angle, occupation weight',angle,J[1,0]**2)
def time_and_sizes(z):
    # Integer vector metric. Time rescaled by 6/5. Multiply by 900*N^2.
    M=np.array([200,600,25,-1296],dtype=object)
    Z=z.astype(object)
    def gram(t):
        b=Z[t[:,1:]]-Z[t[:,0,None]]
        return (b*M)@b.transpose(0,2,1)
    n=exactdet(gram(c))
    assert max(n)<0
    T=tet
    out=c[:960:4,1:]
    assert min(exactdet(gram(out)))>0
    q=exactdet(gram(T))
    print('cap boundary spacelike, timelike, null at 6/5',sum(q>0),sum(q<0),sum(q==0))
    pts=[i for i in range(50) if i!=20]
    starts=z[pts+[20,20]];ends=z[[i+51 for i in pts]+[71,101]]
    norms=np.sum((ends-starts)**2*M,axis=1)
    print('future timelike struts in patch, including two seam banks',sum(norms<0),'of',len(norms))
    assert all(norms<0) and min((ends-starts)[:,3])>0
    for tset in [tet,c]:
        e={tuple(sorted(p)) for r in tset for p in combinations(r,2)}
        u,v=np.array(list(e)).T
        diff=Z[v]-Z[u]
        pi=np.sum(diff**2*M,axis=1)
        print('edge signatures plus minus zero',sum(pi>0),sum(pi<0),sum(pi==0))
    # Oriented three-volume fractions from final tetrahedra.
    d=abs(exactdet(Z[out[:,1:],:3]-Z[out[:,0,None],:3]))
    assert len(d)==240

    vol=[Q(sum(d[out[:,3]==j]),144*N**3) for j in range(91,101)]
    print('top fractions',list(map(float,vol)),'sum',sum(vol))
    A=2*sqrt(6);Vs=8/(3*sqrt(3))
    print('projection bound for 2 ordinary faces, in regular cells',(A/(2*sqrt(3)))**1.5/Vs)
    print('necessary total area for 10 ordinary cells',2*sqrt(3)*(10*Vs)**(2/3))
    for t in [0,.25,.5,.75,1.]:
        print('fractional time, pocket-region volume / site',t,.35*(1-(1-t)**3))
    print('uncorrelated new cell register extension log2',10*np.log2(1680))
if __name__=='__main__':
    z=getfit()
    time_and_sizes(z)
    family(Assembly(),z)
