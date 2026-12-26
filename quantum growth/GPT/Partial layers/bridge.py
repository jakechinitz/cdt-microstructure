"""A site's allowed subsets are order ideals of the product, including the L before a square."""
import csv,itertools,sys,numpy as np
from pathlib import Path
from evolve import read
from volume import T
def model(cost,pile,lam=0.,k=.0459):
    # positive addresses only. Symbols 0..3 stand for unit vectors.
    addresses=[()]+[(i,) for i in range(4)]
    pairs=list(itertools.combinations(range(4),2))
    addresses.extend(pairs)
    addresses.extend([a+(4+i,) for i,a in enumerate(pairs)])
    if pile:addresses.extend([(i,10+i) for i in range(4)])
    n=np.array(list(map(len,addresses)))
    c=np.array([0]+[read('main')[1]['cost']]*4+[1.13334153540876]*6+[cost]*6+([6.15]*4 if pile else []))
    A=np.array([[len(set(i)^set(j))==1 for i in addresses] for j in addresses],float)
    assert not ((A>0)&(abs(n[:,None]-n)!=1)).any()
    P=np.eye(4)[n]/np.sqrt(np.bincount(n))
    J=np.diag(P.T@A@P,1)
    H=-A+np.diag(k*c+lam*n)
    e,q=np.linalg.eigh(H)
    t=np.pi*np.arange(1601)/400
    state=q@(np.exp(-1j*e[:,None]*t)*q[0,:,None])
    p=abs(state)**2
    assert np.max(abs(p.sum(0)-1))<1e-11
    m=n@p
    s=np.sqrt(np.maximum(0,n**2@p-m**2))
    b=p[n==3].sum(0)
    return dict(pile=pile,cost=cost,k=k,lam=lam,states=len(n),edges=int(A.sum()/2),J0=J[0],J1=J[1],J2=J[2],
        half=m[100],half_std=s[100],peak=m.max(),first_pi_peak=m[:401].max(),cross_half=b[100],first_pi_cross=b[:401].max(),max_cross=b.max()),np.c_[t,m,s,b]
def write(name,rows):
    with open(name+'.csv','x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
if __name__=='__main__':
    rows=[]
    for pile in (False,True):
        for cost in [0.,1.98,3*.5383334974014011,9.90]:
            for k,lam in [(0.,0.),(.0459,0.),(.0459,.01),(-.0459,.01),(.0768,0.)]:
                r,d=model(cost,pile,lam,k)
                rows.append(r)
                if not pile and k==.0459 and lam==0:
                    print(cost,r['half'],r['peak'],r['first_pi_cross'],r['max_cross'])
                    if cost==1.98:
                        np.savetxt('bridge_series.csv',d,delimiter=',',header='tau,mean,std,cross',comments='')
    write('bridge',rows)
    # Phase stiffness for a phase exp(i p V) on the marked masks with same count amplitudes.
    z=np.loadtxt(Path(sys.argv[1])/'volumes.csv',delimiter=',',skiprows=1)
    V=z[:,1:][:,T==2.5].ravel()
    n=np.array([i.bit_count() for i in range(256)])
    rows=[]
    for k in range(8):
        lo=np.flatnonzero(n==k)
        hi=np.flatnonzero(n==k+1)
        links=n[lo[:,None]^hi]==1
        dv=(V[hi]-V[lo,None])[links]
        J=links.sum()/np.sqrt(len(lo)*len(hi))
        rows.append(dict(n=k,v0=V[lo].mean(),v1=V[hi].mean(),midpoint=(V[lo].mean()+V[hi].mean())/2,J=J,stiffness=J*np.mean(dv**2),dvmin=dv.min(),dvmax=dv.max()))
    write('stiffness',rows)
    print(np.round([[r['midpoint'],r['stiffness']] for r in rows],5))
