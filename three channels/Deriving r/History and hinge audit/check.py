"""Small, deterministic linear-algebra checks for H.8, P.9 and Q.11.
Run with python -B check.py. No archives or simulations required.
"""
from itertools import combinations, product
from math import log, pi
import numpy as np
import json

def spec(rho):
    eig = np.linalg.eigvalsh(rho)
    assert np.isclose(eig.sum(),1) and eig.min()>-1e-12
    pos = eig[eig>1e-12]
    return dict(rank=int(len(pos)),bits=float(-sum(pos*np.log2(pos))),
                purity=float(sum(pos**2)))

def choi(fn, d):
    units = np.eye(d)
    return np.block([[fn(np.outer(i,j)) for j in units] for i in units])

def reduce(psi, n, keep):
    perm = list(keep)+[i for i in range(n) if i not in keep]
    m = psi.reshape([2]*n).transpose(perm).reshape(2**len(keep),-1)
    return m@m.conj().T

def one():
    # V |i> = |omega>_AR |i>_H. R is the other fresh half of the coherent bond.
    eye=np.eye(2)
    bell=np.array([0,1,1,0])/np.sqrt(2)
    pair=np.outer(bell,bell)
    V=np.kron(bell[:,None],eye)
    assert np.allclose(V.T@V,eye)
    for i,j in product(range(2),repeat=2):
        y=V@np.outer(eye[i],eye[j])@V.T
        assert np.allclose(y,np.kron(pair,np.outer(eye[i],eye[j])))
        assert np.allclose(np.trace(y.reshape(2,4,2,4),axis1=1,axis2=3),eye*(i==j)/2)
    # X purifies the old A. With joint renewal X can be the other exported end.
    psi=np.kron(V,eye)@bell
    names='ARHX'
    cuts={''.join(names[i] for i in S):spec(reduce(psi,4,S))
              for k in (1,2,3) for S in combinations(range(4),k)}
    assert np.isclose(cuts['ARH']['purity'],.5)
    assert np.isclose(cuts['AR']['bits'],0)
    assert np.isclose(cuts['RH']['bits'],2)
    assert max(s['bits'] for s in cuts.values())<2.000001
    # Even if a joint operation scrambles ARH, its spectrum is invariant.
    rho=reduce(psi,4,[0,1,2])
    assert np.allclose(rho,np.kron(pair,eye/2))
    actual=spec(rho)
    separate=spec(np.eye(8)/8)
    local=lambda x: np.trace(x)*eye/2
    joint=lambda x: np.trace(x)*pair
    ranks=dict(one_half=int(np.linalg.matrix_rank(choi(local,2))),
               joint_full_bond=int(np.linalg.matrix_rank(choi(joint,4))),
               independent_halves=int(np.linalg.matrix_rank(choi(lambda x:np.trace(x)*np.eye(4)/4,4))))
    assert list(ranks.values())==[4,4,16]
    # Normalized Q.11 trace at a full turn is 1 for either model.
    # A double turn and a nonzero deficit separate them.
    b=log(2)/(2*pi)
    trace={}
    for title,t in [('full',2*pi),('double',4*pi),('deficit_pi_over_2',1.5*pi)]:
        K=np.eye(2)*np.exp(-b*t)
        triple=np.kron(K,np.kron(K,K))
        # On the actual supported subspace, the positive power has two eigenvalues.
        eig,U=np.linalg.eigh(rho)
        supported=(U*np.where(eig>1e-12,eig,0)**(t/(2*pi)))@U.T
        trace[title]=[float(np.trace(z)) for z in (K,supported,triple)]
        assert np.allclose(trace[title],[np.trace(K),np.trace(K),np.trace(K)**3])
    return dict(choi_ranks=ranks,all_cuts=cuts,actual_ARH=actual,independent_three=separate,
                traces_one_supported_triple=trace)

def path(n):
    # P.9 restriction to d=2 with p=1/2. Each word labels one basis record.
    # The matrix columns below are vectorized Kraus operators for full paths.
    words=set()
    ops=[]
    fixed=0
    for seq in product(range(2),repeat=n+1):
        i,j=seq[0],seq[-1]
        record=tuple(zip(seq,seq[1:]))
        assert record not in words
        words.add(record)
        fixed+=int(i==0)
        k=np.zeros((2,2))
        k[j,i]=2**(-n/2)
        ops.append(k.ravel())
    M=np.array(ops).T
    J=M@M.T
    assert np.allclose(J,np.eye(4)/2)
    assert len(words)==2**(n+1) and fixed==2**n
    return dict(ticks=n,endpoint_choi_rank=int(np.linalg.matrix_rank(J)),allocated_pair_slots_dimension=4**n,
                paths_all_initials=len(words),paths_fixed_initial=fixed,
                paths_fixed_both_endpoints=2**(n-1),endpoint_choi_error=float(abs(J-np.eye(4)/2).max()))

if __name__=='__main__':
    print(json.dumps(dict(bond=one(),records=[path(n) for n in (1,2,3,7)]),indent=2))
