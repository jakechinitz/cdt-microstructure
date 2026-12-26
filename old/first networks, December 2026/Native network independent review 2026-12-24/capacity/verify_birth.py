"""Read the flat construction into the entire unmodified 54 -> 64 complex."""
from birth_layout import *
from sew_spacetime import flat,insert
from pathlib import Path
def getlength(a,Y):
    l=a.sq.copy()
    ids=list(range(51))+[2000+i if i!=20 else 3027 for i in range(50)]+[3026]
    assert len(ids)==102
    pos={i:y for i,y in zip(ids,Y)}
    # Old A and B centers. The two upper banks move toward these centers.
    pos[2400]=np.array([0,0,-.5,1])
    pos[2427]=np.array([0,0,.5,1])
    mask=np.any((a.c>=2040)&(a.c<2050),axis=1)|np.any(a.c==50,axis=1)
    rows={tuple(sorted(t)) for t in a.c[mask]}
    assert rows=={tuple(sorted(t)) for t in np.array(ids)[c]}
    for k,(i,j) in enumerate(a.keys):
        if i in pos and j in pos:l[k]=np.sum((pos[i]-pos[j])**2)
    return l

def volumes(a,l):
    i,j=np.triu_indices(5,1)
    D=np.zeros((len(a.c),5,5))
    D[:,i,j]=D[:,j,i]=l[a.at]
    G=(D[:,:4,4,None]+D[:,None,4,:4]-D[:,:4,:4])/2
    ev=np.linalg.eigvalsh(G)
    print('all 4-simplex Gram min, worst condition number',ev.min(),(ev[:,-1]/ev[:,0]).max())
    assert ev.min()>0
    vols=np.sqrt(np.linalg.det(G))/24
    print('4-volume, pre, post, cap, total',vols[:5184].sum(),vols[5184:-240].sum(),vols[-240:].sum(),vols.sum())
    slices=[]
    for pre in [True,False]:
        z=a.c[(a.c<1000).sum(axis=1)==1]
        z=z[np.any((z>=1000)&(z<2000),axis=1) if pre else np.any(z>=2000,axis=1)]
        z=z[z>=1000].reshape(-1,4)
        V=np.zeros((len(z),4,4))
        for i,j in combinations(range(4),2):
            V[:,i,j]=V[:,j,i]=[l[a.ids[tuple(sorted([t[i],t[j]]))]] for t in z]
        G=(V[:,:3,3,None]+V[:,None,3,:3]-V[:,:3,:3])/2
        vol=np.sqrt(np.linalg.det(G))/6
        internal=(np.any((z>=2040)&(z<2050),axis=1))
        print('incoming' if pre else 'outgoing','3-volume',vol.sum(),'new part',vol[internal].sum())
        if not pre:
            nv=np.array([vol[np.any(z==j,axis=1)].sum() for j in range(2040,2050)])
            print('new cell volumes',nv,'fraction of normal cell',nv/(8/(3*np.sqrt(3))))
        slices.append(vol.sum())
    return np.array(slices)
def check(a,Y,save=False):
    l=getlength(a,Y)
    val,g,d=a.calc(l)
    print('signed determinants min/max',min(-sign*det(Y)),max(-sign*det(Y)))
    print('Regge action',val,'max interior/exterior hinge turns',abs(d[a.total==1]).max(),abs(d[a.total==.5]).max())
    print('max interior edge equation, norm all interior',abs(g[a.inner]).max(),np.linalg.norm(g[a.inner]),'max boundary momentum',abs(g[~a.inner]).max())
    v=volumes(a,l)
    assert min(-sign*det(Y))>0
    assert max(abs(d))<1.e-8 and max(abs(g))<1.e-8 and np.ptp(v)<1.e-8
    if save:
        p=Path('flat_birth_lengths.npz')
        if not p.exists():np.savez_compressed(p,squared_lengths=l,edge_ids=np.array(a.keys),simplices=a.c,coordinates=Y)
    return l
if __name__=='__main__':
    check(Assembly(),np.load('birth_fit.npy'),True)
