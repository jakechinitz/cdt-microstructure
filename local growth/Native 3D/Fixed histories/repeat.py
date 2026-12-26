"""Repeat one 6-to-26 move per spacetime supercell. Check the full resonant
eigenspace of a period, including its couplings to the constant spin plane."""
from light_bridge import *

def cycle(L,N,switches,k):
    # Time origin is 0, spacetime translation after N ticks is (N/4,...).
    require(N%4==0 and N>=8 and L>=3)
    positions=np.array(list(product(range(L),repeat=3)))
    def site(x):return np.ravel_multi_index(tuple(x[:3]),(L,)*3,mode='wrap')
    dim=4*L**3
    A=np.eye(dim,dtype=complex).reshape(-1,4,dim)
    for t in range(N):
        h=S@A
        for j in range(4):
            target=np.ravel_multi_index(tuple((positions+basis[j,:3]).T),(L,)*3,mode='wrap')
            A[target,j]=np.exp(-1j*dirs[j]@k)*h[:,j]
        if t<len(switches):
            s=switches[t]
            require(t==sum(s['new'][0]))
            u,links,_=mixer(s)
            for j,e in enumerate(links):
                A[site(e[1]),axis(e)]=sum(u[j,i]*np.exp(-1j*(np.array(e[1])-a[0])@dirs@k)*h[site(a[0]),axis(a)] for i,a in enumerate(links))
    final=np.ravel_multi_index(tuple((positions+N//4).T),(L,)*3,mode='wrap')
    return A[final].reshape(dim,dim)

def analyze(L,N,switches):
    F0=cycle(L,N,switches,np.zeros(3))
    I=np.eye(len(F0))
    base=np.tile(V0,(L**3,1))/np.sqrt(L**3)
    _,sing,right=np.linalg.svd(F0-I)
    null=right[sing<1e-9].conj().T
    unitary=abs(F0.conj().T@F0-I).max()
    errors=[]
    for h in [1e-4,1e-5]:
        projected=[];connecting=[]
        for a in range(3):
            u=np.eye(3)[a]*h
            d=1j*(cycle(L,N,switches,u)-cycle(L,N,switches,-u))@base/(2*h*N)
            projected.append(abs(base.conj().T@d-P[a]/3).max())
            connecting.append(np.linalg.norm(null.conj().T@(d-base@P[a]/3)))
        errors.append([float(max(projected)),float(max(connecting))])
    print(L,N,len(switches),'resonances',null.shape[1],'gap',round(min(sing[sing>=1e-9]),7),
          'unitarity %.2g'%unitary,'uniform %.2g'%abs(F0@base-base).max(),'errors',errors,flush=True)

if __name__=='__main__':
    first=next(x for x in enumerate_regular() if x['size']==6 and x['fresh']==0 and x['new_primitive_links']==3)
    gates=make(first)['switches']
    for L,N in [(3,8),(4,8),(3,12),(4,12)]:
        analyze(L,N,[])
        analyze(L,N,gates)
