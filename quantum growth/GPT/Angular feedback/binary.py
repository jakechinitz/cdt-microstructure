from angles import c,alpha
import numpy as np,csv
from scipy.sparse import load_npz,coo_matrix,diags
from scipy.special import jv
from scipy.sparse.linalg import expm_multiply
from itertools import combinations
def data():
    a=np.load('cube.npz')
    return a['n'],a['E'],a['M'],a['nb'],load_npz('hop.npz')
def cheb(A,d,init,t):
    rad=abs(A).sum(1).A1;m=(max(d+rad)+min(d-rad))*.5
    s=1.001*max(abs(d-m)+rad)
    P=(A+diags(d-m))*(1/s)
    j=np.arange(int(max(abs(t))*s+14*np.cbrt(max(abs(t))*s)+30))
    cf=2*(-1j)**(j[:,None]%4)*jv(j[:,None],s*t)
    cf[0]*=.5
    a=init;b=P@a
    U=cf[0,:,None]*a+cf[1,:,None]*b
    for no,h in enumerate(cf[2:],2):
        a,b=b,2*(P@b)-a
        if np.iscomplexobj(init):U+=h[:,None]*b
        else:
            if no%2:U.imag+=h.imag[:,None]*b
            else:U.real+=h.real[:,None]*b
    return np.exp(-1j*m*t[:,None])*U
def small(n,E,M,nb,A):
    # Unreduced all marked configurations through three extras.
    x=[f for k in range(4) for f in combinations(range(27),k)]
    idx={s:i for i,s in enumerate(x)};rows=[];cols=[];w=[];nn=[];ee=[]
    for i,f in enumerate(x):
        nn.append(len(f))
        ee.append(sum(l in nb[k] for k,l in combinations(f,2)))
        if len(f)<3:
            for k in set(range(27))-set(f):
                rows.append(i);cols.append(idx[tuple(sorted(f+(k,)))])
                w.append((2+sum(j in nb[k] for j in f))/8)
    nn=np.array(nn);ee=np.array(ee)
    Q=coo_matrix((w,(rows,cols)),shape=(len(x),len(x))).tocsr()
    e=np.zeros(len(x));e[0]=1
    v=expm_multiply(-1j*1.35*(Q+Q.T+diags(diagonal(nn,ee,.99,'full'))),e)
    ix=n<=3;q=np.zeros(ix.sum());q[0]=1
    u=cheb(A[ix,:][:,ix],diagonal(n[ix],E[ix],.99,'full'),q,np.array([1.35]))[0]
    error=np.max(abs(np.bincount(nn*10+ee,weights=abs(v)**2)-np.bincount(n[ix]*10+E[ix],weights=abs(u)**2)))
    assert error<1.e-10
    return error
def diagonal(n,E,r,case):
    mean=3*n*(n-1)/26
    a=(2*np.pi+6*c)*n
    delta={'full':a+c*E,'matched':a+c*mean,'off':0.,'noflip':a,'reverse':-a-c*E}
    return -2*r*n-alpha*delta[case]
def main():
    n,E,M,nb,A=data()
    print('direct histogram',small(n,E,M,nb,A),flush=True)
    t=np.arange(9)/4
    excess=E-3*n*(n-1)/26
    with open('binary.csv','x',newline='') as f,open('hist.csv','x',newline='') as o:
        w=csv.writer(f);w.writerow('r initial law t n sd contact excess tetra prob0 prob27 normerr energyerr'.split())
        bins=csv.writer(o);bins.writerow('r initial law t n probability excess_at_n'.split())
        for r in [.99,.85,1.]:
            for seed in ['empty','broad']:
                a=np.sqrt(M/2.**27) if seed=='broad' else (n==0).astype(float)
                for case in (['full','matched','off','noflip','reverse'] if r==.99 else ['full','matched']):
                    d=diagonal(n,E,r,case)
                    U=cheb(A,d,a,t);p=abs(U)**2
                    norm=abs(p.sum(1)-1)
                    ener=((U.conj()*(A@U.T).T).real+p*d).sum(1)
                    err=abs(ener-ener[0])
                    assert max(err)<1e-7 and max(norm)<1e-7
                    if seed=='empty' and r==.99 and case=='full':
                        rev=np.linalg.norm(cheb(A,d,U[-1],np.array([-2.]))[0]-a)
                        print('reverse',rev,flush=True); assert rev<1e-7
                    for tm,P,en,nr in zip(t,p,err,norm):
                        mu=P@n;h=np.bincount(n,weights=P)
                        ex=np.bincount(n,weights=P*excess)
                        for k in range(28):
                            bins.writerow([r,seed,case,tm,k,h[k],ex[k]/h[k] if h[k]>1.e-12 else None])
                        w.writerow([r,seed,case,tm,mu,np.sqrt(P@((n-mu)**2)),P@E,P@excess,162+6*mu+(P@E if case!='noflip' else 0),h[0],h[-1],nr,en])
                    f.flush();o.flush();print(r,seed,case,round(mu,6),round(P@excess,6),flush=True)
if __name__=='__main__':main()
