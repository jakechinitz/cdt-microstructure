"""Independent finite sums. No simulation input. Python 3, numpy."""
import os,math,json,itertools as it,hashlib
from collections import Counter
from pathlib import Path
import numpy as np
import psutil
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
os.chdir(Path(__file__).resolve().parent)
tex=Path('../../../01 Current Papers/Full/Entropic Scalar EFT.tex')
eta=0.0298668443935
def labels():
    M=np.indices((7,)*4)-3
    collision=sum((M[i]==M[j]).astype(int) for i,j in it.combinations(range(4),2))
    k2=48-(M.sum(0)**2-(M*M).sum(0))/3.
    return collision,k2
def tensor(beta,penalty,eta):
    coll,k2=labels()
    if beta==0:return np.ones_like(k2)
    if penalty is None:return (coll==0)*np.exp(-beta*eta*k2)
    return np.exp(-beta*(eta*k2+penalty*coll))
def local():
    col,K=labels()
    W=tensor(1,None,eta);p=W/W.sum()
    q=p.sum((1,2,3));nonzero=p[p>0]
    ans=dict(states=int(2*np.count_nonzero(p)),mean_K2=float((p*K).sum()),trace=float(p.sum()),
        purity=float((p*p).sum()/2),single_face_probs=q.tolist(),
        H_face_bits=float(-q@np.log2(q)),max_match_bound=float(2*q.max()),
        g_cell=float(-nonzero@np.log(nonzero/2)))
    assert ans['states']==1680 and abs(ans['mean_K2']-50.223)<.001
    assert abs(ans['trace']-1)<1e-13 and abs(ans['g_cell']-7.4198)<.0001
    # A complete replacement over any dimensions has the outer product form below.
    probs=np.stack([nonzero/2]*2).reshape(-1)
    prob2=np.outer(probs,probs)
    assert abs(prob2.sum()-1)<1e-12
    # Compose via a factorized middle sum, test the round trip on a non-probability vector.
    x=np.linspace(-.7,.8,len(probs))
    assert np.max(abs(probs*(prob2*x.sum()).sum()-probs*x.sum()))<1e-12
    ans['two_cell_norm']=float(prob2.sum())
    b=math.log(2)/(2*math.pi)
    ans['hinge_err']=max(abs((2*np.prod(np.exp(-b*np.array(w))))**r-math.exp(b*r*(2*math.pi-sum(w)))) for r in [1,3] for w in [[.5,.9,1.4],[math.pi]*2,[1.2]*7])
    return ans
def faces(cell):return it.combinations(cell,len(cell)-1)
def sub(tets,cell,v):
    assert cell in tets
    return (tets-{cell}) | {tuple(sorted((*f,v))) for f in faces(cell)}
def sphere(moves):
    tets=set(faces(tuple(range(5))))
    for v,c in enumerate(moves,5):tets=sub(tets,c,v)
    return sorted(tets)
def product(tets,K):
    slabs=set()
    for t in range(K):
        for tet in tets:
            for j in range(4):
                bot=[8*t+v for v in tet[:j+1]]
                top=[8*((t+1)%K)+v for v in tet[j:]]
                slabs.add(tuple(sorted(bot+top)))
    f=Counter(w for c in slabs for w in faces(c))
    assert set(f.values())=={2} and len(slabs)==4*K*len(tets)
    kinds=Counter(min(Counter(v//8 for v in c).values()) for c in slabs)
    return [len(set(it.chain.from_iterable(slabs))),kinds[1],kinds[2]]
def incidence(tets):
    face=Counter(f for t in tets for f in faces(t))
    assert set(face.values())=={2} and len(face)==2*len(tets)
    tri={f:i for i,f in enumerate(sorted(face))}
    return [tuple(tri[f] for f in faces(t)) for t in tets]
def contract(tets,W,reverse=False):
    nodes=[(idx,W,frozenset(t)) for idx,t in zip(incidence(tets),tets)]
    if reverse:nodes.reverse()
    while len(nodes)>1:
        cost=[]
        # Undo a stellar subdivision before merging other cells. The four
        # children leave four external indices, regardless of their tensor.
        vertex=max(max(vertices) for _,_,vertices in nodes)
        for (i,(x,_,vx)),(j,(y,_,vy)) in it.combinations(enumerate(nodes),2):
            if vertex>=5 and (vertex not in vx or vertex not in vy):continue
            common=sorted(set(x)&set(y))
            if common:
                cost.append((len(x)+len(y)-2*len(common),-len(common),i,j,common))
        sz,_,i,j,common=min(cost)
        assert sz<=6
        y,B,vy=nodes.pop(j);x,A,vx=nodes.pop(i)
        z=tuple(v for v in x+y if v not in common)
        C=np.tensordot(A,B,axes=([x.index(k) for k in common],[y.index(k) for k in common]))
        assert C.ndim==len(z)==sz
        vertices=vx|vy
        if vertex>=5 and all(vertex not in vv for _,_,vv in nodes):
            assert len(z)==4
            vertices=vertices-{vertex}
        nodes.append((z,C,vertices))
    return float(nodes[0][1])/7**(2*len(tets))
def shape(tets):
    occ=Counter(a for t in tets for a in t)
    edge=Counter(e for t in tets for e in it.combinations(t,2))
    return dict(tets=tets,orders=sorted(occ.values()),edges=dict(Counter(edge.values())),closed4_counts=product(tets,40))
def compute():
    A=sphere([(0,1,2,3),(0,1,2,4),(0,1,3,4)])
    B=sphere([(0,1,2,3),(0,1,2,5),(0,1,2,6)])
    ans=dict(source_sha256=hashlib.sha256(tex.read_bytes()).hexdigest(),local=local(),A=shape(A),B=shape(B))
    assert ans['A']['orders']!=ans['B']['orders'] and ans['A']['closed4_counts']==ans['B']['closed4_counts']==[320,1120,1120]
    for case,beta,penalty,e in [('off',0,3,eta),('soft_J',1,3,.0298668),('hard',1,None,eta),('only_exclusion',1,None,0.)]:
        W=tensor(beta,penalty,e);res={}
        for name,tt in [('A',A),('B',B)]:
            z=contract(tt,W);z2=contract(tt,W,True)
            assert abs(z2/z-1)<1.e-12 and z>0
            if beta==0:assert abs(z-1)<1.e-12
            if e==0:assert abs(z/contract(tt,W.astype('int64'))-1)<1.e-12
            res[name]=dict(Z=z,ln_relative_to_independent=math.log(z)-len(tt)*math.log(W.mean()),order_error=abs(z2/z-1))
        ratio=res['B']['Z']/res['A']['Z']
        res.update(B_over_A=ratio,log_ratio=math.log(ratio),repeated_40=ratio**40)
        ans[case]=res
    return ans
if __name__=='__main__':
    r=compute();print(json.dumps(r['local']))
    for key in ['A','B']:print(key,r[key]['orders'],r[key]['edges'])
    for key in ['off','soft_J','hard','only_exclusion']:print(key,r[key])
    with open('trace_results.json','x') as f:json.dump(r,f,indent=2)
