"""Reversible pair Hamiltonian. Root filter is a real even function of H, before unitary evolution."""
from root import graph
from scipy.sparse import diags,tril
from scipy.fft import dct
from scipy.linalg import eigh
import numpy as np,csv

def evolve(N,r,start,times=(0.,.5,1.),width_factor=1.,kind='even',states=False):
    A,n,B,z,d=graph('pair',N);V=n+B
    H=-A-diags(2*r*V)
    C=tril(A,-1).tocsr()
    size=start+B
    s=width_factor*size**(1/3)
    init=(n==start)*np.exp(-d.astype(float)**2/(8*s*s))
    if kind=='sharp':init=((n==start)&(d==0)).astype(float)
    init/=np.linalg.norm(init)
    # Absolute energies with original qV price, no offset other than numerical centering.
    D=A@np.ones(len(n));lo=min(-2*r*V-D);hi=max(-2*r*V+D)
    mid=(hi+lo)*.5; radius=.50001*(hi-lo)
    Q=(H-diags(np.full(len(n),mid)))/radius
    m=2**int(np.ceil(np.log2(16*(hi-lo+100))))
    E=mid+radius*np.cos(np.pi*(np.arange(m)+.5)/m)
    ts=np.asarray(times)
    fn=np.exp(-.5*(E/s)**2) if kind!='none' else np.ones(m)
    coeff=dct(fn[:,None]*np.exp(-1j*E[:,None]*ts),type=2,axis=0)/m
    coeff[0]/=2
    order=np.max(np.where(abs(coeff)>1e-14)[0])+3
    assert order<m//2 and abs(coeff[order:]).max()<1e-13
    a=init;b=Q@a
    u=coeff[0,:,None]*a+coeff[1,:,None]*b
    for j in range(2,order):
        a,b=b,2*(Q@b)-a
        for i,c in enumerate(coeff[j]):
            if abs(c)>1.e-15:u[i]+=c*b
    if N<25:
        e,R=eigh(H.toarray())
        ref=((R.T@init)*(np.exp(-.5*(e/s)**2) if kind!='none' else 1))[None,:]*np.exp(-1j*ts[:,None]*e[None,:])
        assert abs(u-ref@R.T).max()<1e-10
    strength=np.linalg.norm(u[0])**2;u/=np.sqrt(strength)
    p=abs(u)**2
    assert np.max(abs(p.sum(1)-1))<1e-9
    if states:
        yield H,C,n,d,u
        return
    Y=p@V
    current=-2*np.imag(np.sum(np.conj(u)*(C@u.T).T,axis=1))
    energy=np.real(np.sum(np.conj(u)*(H@u.T).T,axis=1))
    assert max(abs(energy-energy[0]))<1.e-8 and abs(current[0])<1.e-9
    rms=np.linalg.norm(H@u.T,axis=0)
    hist=np.array([np.bincount(n,weights=v) for v in p])
    for i,t in enumerate(times):
        yield [N,r,start,kind,width_factor,t,order,strength,Y[i],Y[i]/Y[0],np.sqrt(max(0,p[i]@V.astype(float)**2-Y[i]**2))/Y[i],p[i]@d/Y[i],
               energy[i]/Y[i],rms[i]/Y[i],current[i]/Y[i],(p[i]@(V>size)),hist[i,-10:].sum(),abs(p[i].sum()-1)],hist[i]
def trial(obs,bins,N,r,start,fac=1.,kind='even'):
    for row,hist in evolve(N,r,start,width_factor=fac,kind=kind):
        obs.writerow(row)
        for j,p in enumerate(hist):
            if p>1.e-11:bins.writerow([N,r,start,kind,fac,row[5],j+2,p])
    print(N,r,start,kind,'t1',np.round([row[i] for i in [9,10,13,15,16]],6),flush=True)
def files(tag,items):
    with open(tag+'.csv','x',newline='') as f,open(tag+'_bins.csv','x',newline='') as g:
        a=csv.writer(f); b=csv.writer(g)
        a.writerow('N r start kind width_factor t order fraction V ratio cv rough EperV rmsPerV currentPerV above edge normerr'.split())
        b.writerow('N r start kind width_factor t volume mass'.split())
        for item in items:
            trial(a,b,*item);f.flush();g.flush()
if __name__=='__main__':
    list(evolve(20,.85,6))
    files('filter',[(N,r,k) for N,k in [(140,16),(210,32),(320,64),(408,96),(498,96)] for r in [.85,.99]])
