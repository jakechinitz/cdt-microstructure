"""Reversible support change preserving the two zero-momentum spin states."""
from channels import *
from itertools import permutations

dirs=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
basis=np.eye(4,dtype=int)
P=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
V0=np.array([np.linalg.eigh(np.einsum('a,aij->ij',x,P))[1][:,-1].conj() for x in dirs])/np.sqrt(2)
S=2*V0@V0.conj().T-np.eye(4)
def axis(edge):
    d=np.array(edge[1])-edge[0]
    require((d>=0).all() and d.sum()==1)
    return int(d.argmax())
def mixer(s,phase=1j):
    x=s['old_pair'][0];z=s['old_pair'][1]
    y=s['existing']
    links=[x,y,z]
    ids=[axis(e) for e in links]
    V=V0[ids]
    # Unique unoccupied combination up to phase in the three wire space.
    proj=np.eye(3)-V@np.linalg.solve(V.conj().T@V,V.conj().T)
    U=np.eye(3)+(phase-1)*proj
    require(abs(U[2,0])>1e-6)
    actual={(tuple(links[i][0]),tuple(links[j][1])) for i,j in product(range(3),repeat=2) if abs(U[j,i])>1e-8}
    require(actual==set(links)|{s['new']})
    return U,links,dict(axes=ids,p_new=abs(U[2,0])**2,
        inverse=abs(U.conj().T@U-np.eye(3)).max(),spin_error=abs(U@V-V).max())
def pulse(switches,k,L=4):
    # Fourier input and output demodulated by physical site position. Spatial
    # translations labeled by the first three integer coordinates modulo L.
    def site(x):return np.ravel_multi_index(tuple(x[:3]),(L,)*3,mode='wrap')
    h=np.broadcast_to(V0,(L**3,4,2)).copy()
    sites=np.array(list(product(range(L),repeat=3)))
    for s in switches:
        u,links,_=mixer(s)
        h=S@h
        result=np.zeros_like(h)
        for j in range(4):
            result[np.ravel_multi_index(tuple((sites+basis[j,:3]).T),(L,)*3,mode='wrap'),j]=np.exp(-1j*dirs[j]@k)*h[:,j]
        for j,e in enumerate(links):
            result[site(e[1]),axis(e)]=sum(u[j,i]*np.exp(-1j*(np.array(e[1])-a[0])@dirs@k)*h[site(a[0]),axis(a)] for i,a in enumerate(links))
        h=result
    flat=V0.conj().T@h.mean(axis=0)
    return flat,np.linalg.norm(h-V0@flat)/np.sqrt(2*len(h))
if __name__=='__main__':
    rows=[x for x in enumerate_regular() if x['size']==6 and x['fresh']==0 and x['new_primitive_links']==3]
    checks=[]
    for r in rows:
        ex=make(r)
        for s in ex['switches']:
            checks.append(mixer(s)[2])
    print('mixers',len(checks),'worst inverse',max(x['inverse'] for x in checks),'worst spin',max(x['spin_error'] for x in checks))
    print('probabilities for chosen phase',Counter(round(float(x['p_new']),8) for x in checks))
    single=make(rows[0])['switches']
    for h in (1.e-2,1.e-3,1.e-4,1.e-5):
        errors=[];leaks=[]
        for a in range(3):
            v=np.eye(3)[a]*h
            plusk,leak=pulse(single,v)
            minusk,_=pulse(single,-v)
            errors.append(abs(1j*(plusk-minusk)/(6*h)-P[a]/3).max())
            leaks.append(leak)
        print(h,'worst projected slope error',max(errors),'outside uniform spin space, amplitude',max(leaks))
