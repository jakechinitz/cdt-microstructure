"""Exact finite, marked-site Hamiltonian. No expansion, effective action, or clock fit as input."""
import numpy as np, csv,json,itertools,sys
from pathlib import Path
from datetime import datetime
from cuts import pairs,profile,sites

def read(name):
    with open(name+'.csv') as f:
        return {int(r['mask']):{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)}
def legal(r):
    return not (r['bad'] or r['miss'] or r['wall']) and max(r['maxin'],r['maxout'])<=4
def connected(m):
    left={i for i in range(M) if (m>>i)&1}
    if not left:return True
    seen={left.pop()}
    while left:
        new={v for v in left if any((u,v) in pairs or (v,u) in pairs for u in seen)}
        if not new:return False
        seen.update(new)
        left-=new
    return True
def geometry(main,wide):
    costs=np.array([main[m]['cost'] for m in range(2**M)])
    def sig(m):
        if not m:return ()
        p=np.array([sites[i] for i in range(M) if (m>>i)&1])
        p-=p.min(axis=0)
        return min(tuple(sorted(map(tuple,p[:,perm]))) for perm in itertools.permutations(range(3)))
    groups={}
    for m,c in enumerate(costs):
        groups.setdefault(sig(m),[]).append(c)
        assert sum(profile(m))==main[m]['flux']
    return dict(invalid=[m for m in range(2**M) if not legal(main[m])],wide_bad=[m for m in wide if not legal(wide[m])],
        n_wide=len(wide),drift=max((abs(wide[m]['cost']-costs[m]) for m in wide),default=None),
        shapes=len(groups),symmetry_error=max(float(np.ptp(g)) for g in groups.values()),
        range=[costs.min(),costs.max()],max_r=max(main[i]['far'] for i in range(2**M)),
        pieces=sum(main[m]['pieces'] for m in range(2**M)))
def calc(main,front):
    masks=[m for m in range(2**M) if legal(main[m]) and (not front or connected(m))]
    idx={m:i for i,m in enumerate(masks)}
    L=len(masks)
    n=np.array([m.bit_count() for m in masks])
    c=np.array([main[m]['cost'] for m in masks])
    f=np.array([profile(m,4) for m in masks])
    A=np.zeros((L,L))
    with (dest/('front_edges.csv' if front else 'edges.csv')).open('x',newline='') as file:
        w=csv.writer(file)
        w.writerow(['from_mask','to_mask','site','delta_cost'])
        for m,i in idx.items():
            for k in range(M):
                v=m^(1<<k)
                if v in idx:
                    j=idx[v]
                    A[i,j]=1.
                    if v>m:w.writerow([m,v,k,c[j]-c[i]])
    assert np.array_equal(A,A.T)
    counts=np.bincount(n,minlength=M+1)
    P=np.eye(M+1)[n]/np.sqrt(counts)
    J=np.diag(P.T@A@P,1)
    assert np.allclose(P.T@P,np.eye(M+1))
    if L==2**M:assert np.allclose(J,np.sqrt((np.arange(M)+1)*(M-np.arange(M))))
    result=dict(states=L,edges=int(A.sum()/2),occupations=counts.tolist(),J=J.tolist(),
        max_jump=float(np.max(abs(c[:,None]-c)*A)),cost_by_n=[(c[n==i].min(),c[n==i].max()) for i in range(M+1)],sims={})
    t=np.pi*np.arange(1601)/400
    ref={}
    for k in [0.,.0459,.0768,1.]:
        H=-A+k*np.diag(c)
        B=H@P
        link=np.linalg.norm(B-P@(P.T@B),axis=0)
        ev,Q=np.linalg.eigh(H)
        phase=np.exp(-1j*ev[:,None]*t)
        init={'empty':np.eye(L)[0],'seed':np.eye(L)[idx[1]],'full':np.eye(L)[-1],
              'equal':np.ones(L)/np.sqrt(L)}
        for seed,x in init.items():
            psi=Q@((Q.T@x)[:,None]*phase)
            prob=np.abs(psi)**2
            avg=n@prob
            std=np.sqrt(np.maximum(0,(n*n)@prob-avg**2))
            levels=(n[:,None]==np.arange(M+1)).T@prob
            meanflux=f.T@prob
            lost=1-(np.abs(P.T@psi)**2).sum(0)
            norm=np.max(abs(prob.sum(0)-1))
            energy=np.max(abs(np.sum(psi.conj()*(H@psi),axis=0)-x@H@x))
            assert norm<1e-10 and energy<1e-10
            if k==0:
                ref[seed]=(avg,levels)
                if L==2**M and seed=='empty':
                    assert np.max(abs(avg-M*np.sin(t)**2))<1e-10
                    assert np.max(abs(std**2-M*(np.cos(t)*np.sin(t))**2))<1e-10
            dm=abs(avg-ref[seed][0])
            tv=np.sum(abs(levels-ref[seed][1]),0)/2
            name=('front' if front else 'all')+'_'+str(k)+'_'+seed
            result['sims'][name]=dict(k=k,seed=seed,norm=norm,energy=energy,HP_leak=link.tolist(),
                max_leak=lost.max(),max_diff=dm.max(),max_TV=tv.max(),max_first_diff=dm[:401].max(),
                mean=avg[[100,200,400,1600]].tolist(),std=std[[100,200,400,1600]].tolist(),
                central_flux=meanflux[2,[100,200,400,1600]].tolist(),max_n=avg.max(),min_n=avg.min())
            np.savetxt(dest/(name+'.csv'),np.c_[t,avg,std,meanflux.T,lost,levels.T],fmt='%.13g',delimiter=',',
                header=','.join(['tau','mean','std']+['flux'+str(i) for i in range(5)]+['out_of_symmetric']+['p'+str(i) for i in range(M+1)]),comments='')
    return result
if __name__=='__main__':
    M=int(sys.argv[1]) if len(sys.argv)>1 else 8
    dest=Path('quantum_'+str(M)+'_'+datetime.now().strftime('%H%M%S_%f'))
    dest.mkdir()
    a=read('main')
    b=read('wide') if M==8 and Path('wide.csv').is_file() else {}
    out={'geometry':geometry(a,b),'all':calc(a,False),'front':calc(a,True)}
    (dest/'results.json').write_text(json.dumps(out,indent=2))
    print(dest,out['geometry'])
    for g in ['all','front']:
        print(g,out[g]['states'],out[g]['edges'],out[g]['J'])
        for name,d in out[g]['sims'].items():
            if d['seed']=='empty':
                print(name,'max diffs',d['max_diff'],d['max_TV'],'mean',d['mean'][:3])
