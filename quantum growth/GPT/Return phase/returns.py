"""Finite geometry plus explicit one-copy excited bonds. All coefficients in units g=1."""
import numpy as np
from itertools import product
from collections import Counter
from scipy.linalg import eigh,expm
import csv
h=.5
tests=[(2,2,2,2),(8,0,0,0),(4,4,0,0),(4,3,1,0)]
def links(x):
    # Links in excess of one unsplit axial link per position.
    edges=set()
    for i,k in enumerate(x):
        j=(i+1)%4
        for t in range(k):
            edges.add(('split',i,t))
            if t<x[j]:edges.add(('side',i,t))
    return edges
def neighbors(x):
    for i,k in enumerate(x):
        for delta in (1,-1):
            if k==0 and delta<0:continue
            y=list(x);y[i]+=delta
            yield tuple(y)
def channels(x,y):
    if sum(y)<sum(x):x,y=y,x
    p=next(i for i in range(4) if y[i]!=x[i])
    # Each gap position of the shorter stack has one contribution per net added link
    for position in range(x[p]+1):
        for link in sorted(links(y)-links(x)):
            yield (x,y,position,link)
def unused(x):
    # Inventory of axial and side attempts assigned to one geometry.
    # For a lateral pair k,l the common ranks take two contacts each,
    # plus one contact at the step if the heights differ.
    # There are k+l+1 budget entries. List those not paired.
    for i,k in enumerate(x):
        j=(i+1)%4
        a=set(range(k));b=set(range(x[j]))
        loose=sorted(a^b)
        if not loose:yield (x,i,'cap')
        else:
            for r in loose:yield (x,i,r)
def count(x):
    out=Counter(k for y in neighbors(x) for k in channels(x,y))
    assert set(out.values())=={1}
    side=sum(x[i]!=x[i-1] for i in range(4))
    assert len(out)==2*len(links(x))+4+side
    assert len(out)+len(list(unused(x)))==4*sum(x)+8
    return len(out)
def ball(x,depth,blocked):
    S={x}
    for _ in range(depth):S|={y for z in S for y in neighbors(z)}
    sites=[x]+sorted(S-{x});idx={z:i for i,z in enumerate(sites)}
    cols=[]
    for i,z in enumerate(sites):
        for y in neighbors(z):
            if y in S and z<y:
                for _ in channels(z,y): cols.append((i,idx[y]))
        if blocked:
            for _ in unused(z):cols.append((i,))
    M=np.zeros((len(S),len(cols)))
    for j,r in enumerate(cols):
        for i in r:M[i,j]=1
    return sites,idx,M
def bond_check():
    X=np.array([[0.,1.],[1.,0.]])
    Z=np.diag([1.,-1.])
    om=np.ones(2)/np.sqrt(2);chi=Z@om
    assert abs(om@chi)<1e-13 and np.allclose((np.eye(2)-X)@chi,2*chi)
    assert np.allclose((np.eye(2)-X)@om,0)
    # In a common frame X fixes the vacuum, Z connects it to the odd bond.
    assert abs(chi@X@om)<1e-13 and abs(chi@Z@om-1)<1e-13
def star(x,depth,blocked):
    sites,idx,M=ball(x,depth,blocked)
    G=M@M.T
    assert G[0,0]==count(x)+blocked*len(list(unused(x)))
    hop=np.array([len(list(channels(x,y))) for y in neighbors(x)])*h
    nbr=[idx[y] for y in neighbors(x)]
    assert np.allclose(h*G[0,nbr],hop)
    s,U=eigh(G);s=np.maximum(s,0.)
    for gap in [2.,32.,512.,8192.,131072.,2097152.]:
        # H = [0, sqrt(h*gap) M ; sqrt(h*gap) M.T , gap I]
        root=np.sqrt(gap**2+4*h*gap*s)
        low=-2*h*gap*s/(gap+root)
        high=gap-low
        L=high/root
        Hlow=(U*low)@U.T
        assert np.allclose(Hlow,Hlow.T)
        w=U[0]**2
        deriv=w@(low*L+high*(1-L))
        assert abs(deriv)<1e-8
        # Finite-time raw return, including fast component
        t=1.e-3
        signal=w@(L*np.exp(-1j*t*low)+(1-L)*np.exp(-1j*t*high))
        if gap==32 and depth==1:
            H=np.block([[np.zeros_like(G),np.sqrt(h*gap)*M],
                        [np.sqrt(h*gap)*M.T,gap*np.eye(M.shape[1])]])
            Y=expm(-1j*t*H)
            assert abs(signal-Y[0,0])<1e-12
            assert np.max(abs(Y.conj().T@Y-np.eye(len(Y))))<1e-11
            assert np.allclose(eigh(H,eigvals_only=True)[:len(G)],low[::-1])
        yield [''.join(map(str,x)),depth,blocked,gap,len(sites),M.shape[1],Hlow[0,0],
               -np.angle(signal)/t,1-abs(signal)**2,1-w@L,
               np.max(abs(Hlow[0,nbr]+hop)),deriv]
if __name__=='__main__':
    bond_check()
    spectra=[]
    with open('fixed12.csv','x',newline='') as f:
        w=csv.writer(f)
        w.writerow('state extra_links step_edges equal_edges shared single E_shared E_all E_link'.split())
        for x in product(range(9),repeat=4):
            if sum(x)!=8: continue
            D=count(x);L=len(links(x));Q=sum(x[i]!=x[i-1] for i in range(4))
            row=[''.join(map(str,x)),L,Q,4-Q,D,len(list(unused(x))),-h*D,-h*(D+len(list(unused(x)))),-2*h*L]
            if x in tests:print(row)
            w.writerow(row)
    for depth in (1,2,3):
        for blocked in [0,1]:
            res=np.array([list(star(x,depth,blocked)) for x in tests],object)
            if depth==3:
                print('single states allowed',blocked,'gap, dressed high-even, finite-time high-even, dressed matched, hop error')
                for j in range(res.shape[1]):
                    print(*np.round([res[0,j,3],res[1,j,6]-res[0,j,6],res[1,j,7]-res[0,j,7],res[3,j,6]-res[2,j,6],max(res[:,j,10])],7))
            for row in res:spectra.extend(row)
    with open('phase.csv','x',newline='') as f:
        w=csv.writer(f)
        w.writerow('state depth single gap nGeom nExc dressed finiteTime departure highShare maxHopError instantaneous'.split())
        w.writerows(spectra)
