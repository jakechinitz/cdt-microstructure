"""Real time on the full frame-invariant subspace plus a constrained entropy comparison.
Usage: python -B resolution_sim.py --output NEW_NAME.csv (exclusive create).
Requires resolution_graph.npz from the companion script.
"""
import argparse,csv
from pathlib import Path
from math import comb,log2,pi
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import expm
assert __debug__
def build():
    with np.load(Path(__file__).with_name('resolution_graph.npz')) as f:
        i,j,a,b,d,u,p,k=[f[key] for key in 'i j a b d mult p k'.split()]
    n=len(k);N=20
    def sym(x):
        H=sp.csr_matrix((x,(i,j)),shape=(n,n))
        return H+H.T
    # In orthonormal orbit coordinates, each equal microscopic weight is enhanced by sqrt(a*b).
    A=sym(np.sqrt(a*b))
    base=np.sqrt(a*b*d[j].astype(float)/d[i])
    assert np.allclose(base,b*np.sqrt(u[j]/u[i]))
    R=sym(base)
    const=sym(base*np.sqrt(N/(N-k[i])))
    # Same stationary mass on every microstate in both walks. u = template mask counts.
    prob=u/float(1<<N)
    F=prob[j]*b/N
    assert np.max(abs(sym(F)@np.ones(n)/prob-1))<1e-12
    # Reversible maximum entropy on the same allowed up/down transitions.
    # Aggregate flow on an orbit pair is sqrt(ab)*z_i*z_j. Geometric damping.
    z=np.sqrt(prob/(A@np.ones(n)))
    for l in range(5000):
        ratio=z*(A@z)/prob
        if np.max(abs(ratio-1))<1e-13:break
        z/=np.sqrt(ratio)
    assert np.max(abs(ratio-1))<2e-13
    G=z[i]*np.sqrt(a*b)*z[j]
    assert np.max(abs(sym(G)@np.ones(n)/prob-1))<2e-13
    ent=lambda f:-np.sum(f*(np.log2(f/(prob[i]*a))+np.log2(f/(prob[j]*b))))
    print('entropy rate bits/transition, sqrt walk, reversible maximum, difference',ent(F),ent(G),ent(G)-ent(F),'iterations',l,'relative marginal residual',np.max(abs(ratio-1)))
    assert np.isclose(ent(G)-ent(F),2*np.sum(F*np.log2(F/G)),atol=2e-10)
    Max=sym(N*G/np.sqrt(prob[i]*prob[j]))
    print('relative edge magnitude vs sqrt, min max',min(G/F),max(G/F))
    print('max change in up probability',np.max(abs(np.bincount(i,weights=G,minlength=n)/prob-(N-k)/N)))
    print('per-state completions for first two levels',[(int(x),int(y),int(w)) for x,y,w in zip(k,d,u) if x<=2])
    for L in [1,2,3]:
        print('up prob at k',L,'by class (sqrt first, then max)',(N-L)/N,(np.bincount(i,weights=G,minlength=n)/prob)[k==L])
    # Operators for parameter controls. Energy slopes are per link or per unfinished cell in units g.
    Hs={'root':R,'one_budget':const,'reversible_entropy':Max,
        'per_link_0.5':R+sp.diags(.5*k),'partial_cell_0.5':R+sp.diags(.5*p),
        'partial_cell_1':R+sp.diags(p.astype(float))}
    V=sp.csr_matrix((np.sqrt(u/np.array([comb(N,int(x)) for x in k])),(np.arange(n),k)),shape=(n,N+1))
    assert np.allclose((V.T@V).toarray(),np.eye(N+1))
    h=np.sqrt(np.arange(1,N+1)*np.arange(N,0,-1))
    H0=np.diag(h,1)+np.diag(h,-1)
    assert np.linalg.norm((R@V).toarray()-V@H0)<1e-12
    return Hs,V,k,p
def run(out=None,steps=160):
    m,V,k,p=build()
    n=len(k);start=np.zeros(n,complex);start[0]=1
    rows=[]
    for label,H in m.items():
        assert (H-H.T).nnz==0
        t=np.linspace(0,pi,steps+1);dt=-1j*H
        state=expm_multiply(dt,start,start=0,stop=pi,num=steps+1,traceA=dt.diagonal().sum())
        weights=abs(state)**2; P=weights[:,-1]
        err=np.max(abs(weights.sum(axis=1)-1))
        r=expm_multiply(-dt*pi/2,state[steps//2],traceA=-dt.diagonal().sum()*pi/2)
        rev=np.linalg.norm(r-start)
        assert max(err,rev)<1e-9
        leak=np.maximum(0.,1-(abs(V.T@state.T)**2).sum(axis=0))
        if label=='root':assert np.max(abs(P-np.sin(t)**40))<1e-10
        if label=='per_link_0.5':
            a=1+.25**2
            assert np.max(abs(P-(np.sin(t*np.sqrt(a))**2/a)**20))<1e-10
        print(label,'seed P(pi/2)',P[steps//2],'grid max',max(P),'at',t[np.argmax(P)],'max beyond ladder',max(leak),'norm,reverse',err,rev)
        rows.extend(zip([label]*len(t),t,P,weights[:,0],weights@k,weights@p,leak))
    if out:
        with Path(out).open('x',encoding='utf8',newline='') as f:
            w=csv.writer(f);w.writerow(['model','g_times_t','P_full_seed','P_empty','mean_bonds','mean_partial_cells','probability_outside_21_levels']);w.writerows(rows)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output');ap.add_argument('--steps',default=160,type=int)
    args=ap.parse_args()
    assert args.steps>=2 and args.steps%2==0
    run(args.output,args.steps)
