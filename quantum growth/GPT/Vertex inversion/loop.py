"""Vacuum contractions on the four-site side graph. No target in any tensor."""
import numpy as np
from itertools import permutations, product
import csv
from pathlib import Path

ETA = .0298668443935
def vertex(eta):
    a=np.zeros((7,)*4)
    k=np.zeros_like(a)
    for r in permutations(range(7),4):
        z=np.asarray(r)-3
        k[r]=48-(z.sum()**2-z@z)/3
        a[r]=np.exp(-eta*k[r])
    if eta==ETA:
        probs=np.repeat(a[a>0],2)/(2*a.sum())
        assert len(probs)==1680
        print('local count, K2, entropy, norm',len(probs),(k*a).sum()/a.sum(),
              -probs@np.log(probs),np.linalg.norm(np.sqrt(probs)))
    return a
def matrix(a,h):
    return np.einsum('ijkl,k,l->ij',a,h,h)
def tree(a):
    h=np.ones(7)/np.sqrt(7)
    for i in range(200):
        x=matrix(a,h)@h
        x=x/np.linalg.norm(x)
        if np.linalg.norm(x-h)<1e-14: return x
        h=x
    raise ValueError('no convergence')
def check(a,h,tag,eta):
    M=matrix(a,h)
    # Four internal bonds versus three and two stubs. Moving one unit
    # of normalized boundary from a cap to an open port costs no factor.
    M4=np.linalg.matrix_power(M,4)
    den=h@M4@h
    R=np.trace(M4)/den
    e=np.linalg.eigvalsh(M)
    er=e[:-1]/e[-1]
    # Independently contract open chain, with terminals integrated first
    t=np.einsum('ijkl,j,k,l->i',a,h,h,h)
    open_sum=sum(t[i]*M[i,j]*M[j,k]*t[k] for i,j,k in product(range(7),repeat=3))
    closed=sum(M[i,j]*M[j,k]*M[k,l]*M[l,i] for i,j,k,l in product(range(7),repeat=4))
    assert abs(R-closed/open_sum)<1e-12
    if tag=='tree': assert abs(R-1-sum(er**4))<2e-13
    if eta==0: assert abs(R-1-6/6**4)<1e-13
    print(eta,tag,'closed/open',R,'subleading',er)
    return [eta,tag,R,*er]
def run():
    rows=[]
    for eta in (0.,ETA/2,ETA):
        a=vertex(eta)
        for tag,h in [('uniform',np.ones(7)/np.sqrt(7)),('tree',tree(a))]:
            rows.append(check(a,h,tag,eta))
    return rows
if __name__=='__main__':
    rows=run()
    with Path('loop.csv').open('x',newline='') as f:
        w=csv.writer(f);w.writerow(['eta','boundary','ratio',*['e'+str(i) for i in range(6)]])
        w.writerows(rows)
