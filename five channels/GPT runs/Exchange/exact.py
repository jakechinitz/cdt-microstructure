"""Enumerate a small system including all block rejections and parallel swap schedules."""
from settings import *
from exchange_math import *
import itertools,json
def tests():
    # Four states, nonuniform weights and asymmetric proposals.
    q=np.array([.02,.09,.17,.29]); pi=np.array([.11,.34,.17,.38])
    Q=np.array([[.1,.6,.1,.2],[.2,.3,.2,.3],[.25,.35,.25,.15],[.45,.05,.15,.35]])
    def mh(A,lr):
        P=np.zeros_like(A)
        for i,j in itertools.permutations(range(len(P)),2):P[i,j]=A[i,j]*probability(lr(i,j))
        np.fill_diagonal(P,1-P.sum(axis=1))
        return P
    P=mh(Q,lambda i,j:math.log(pi[j]*Q[j,i]/(pi[i]*Q[i,j])))
    proposed=np.linalg.matrix_power(P,5)
    weights=[];kernels=[]
    for l in LAM:
        v=pi*np.exp([bias(l,s) for s in q]);weights.append(v/v.sum())
        kernels.append(mh(proposed,lambda i,j:block_ratio(l,q[i],q[j])))
    def product(mats):
        r=mats[0]
        for a in mats[1:]:r=np.kron(r,a)
        return r
    R=product(weights);M=product(kernels)
    states=list(itertools.product(range(len(pi)),repeat=len(LAM)))
    def swap(i,sign):
        A=np.zeros_like(M)
        for k,z in enumerate(states):
            v=list(z);v[i],v[i+1]=v[i+1],v[i]
            a=probability(sign*swap_ratio(LAM[i],LAM[i+1],q[z[i]],q[z[i+1]]))
            A[k,states.index(tuple(v))]+=a;A[k,k]+=1-a
        return A
    def err(T):return float(np.max(np.abs(R@T-R)))
    def db(T):
        a=R[:,None]*T
        return float(abs(a-a.T).max())
    def sweep(sign):
        T=np.eye(len(R))
        for ep in range(2):
            T=T@M
            for i,j in bonds(ep,len(LAM)):T=T@swap(i,sign)
        return T
    A=sweep(1)
    result=dict(states=len(R),marginal_error=float(np.max(abs(weights[TARGET]-pi))),block_balance=db(M),
                swap_balance=max(db(swap(i,1)) for i in range(3)),two_schedule_invariance=err(A),
                broken_sign_error=err(sweep(-1)),missing_block_correction_error=err(product([proposed]*4)))
    assert max(result[k] for k in ('marginal_error','block_balance','swap_balance','two_schedule_invariance'))<1e-12
    assert min(result['broken_sign_error'],result['missing_block_correction_error'])>1e-4
    return result
def overlap():
    from pathlib import Path
    m={}
    for n in ['C40','C40B','C15','C15B']:
        a=[json.loads(x) for x in (Path('..')/(n+'_metrics.jsonl')).read_bytes().splitlines() if x.endswith(b'}')]
        a=[r for r in a if 100000<r['since']<=150000]
        assert len(a)==250
        m[n]=a
    assert abs(np.mean([z['k4'] for a in m.values() for z in a])-CP[2])<1e-12
    obs={n:[score(r) for r in a] for n,a in m.items()}
    for n,a in m.items():
        for r in a[::10]:
            for f in (lambda s:s[::-1],lambda s:s[13:]+s[:13]):
                assert abs(score(r)-score({k:f(r[k]) for k in ('nv','O')}))<1e-12
    links={}
    for n,b in itertools.combinations(m.keys(),2):
        vals=[probability(swap_ratio(LAM[0],LAM[1],x,y)) for x in obs[n] for y in obs[b]]
        links[n+'_'+b]=float(np.mean(vals))
    return dict(median={n:float(np.median(a)) for n,a in obs.items()},cross_pair_acceptance=links)
if __name__=='__main__':
    print(json.dumps(dict(exact=tests(),historical=overlap()),indent=2))
