from pathlib import Path
import sys,numpy as np,itertools as it,math,csv
sys.path.insert(0,'../Simplex without slices')
from types4 import reps,E,V,labels,status,det
from causal import split
def coefficients(mask,alpha):
    s=np.zeros((5,5),int)
    for i,j in labels(mask):s[i,j]=s[j,i]=1
    D=1+(alpha-1)*s-np.eye(5)
    G=(D[0,1:,None]+D[0,None,1:]-D[1:,1:])/2
    H=np.vstack([-np.ones(4),np.eye(4)]);Q=H@np.linalg.inv(G)@H.T
    ar=np.array([1,math.sqrt(alpha*(4-alpha)/3),math.sqrt((4*alpha-1)/3)])
    total=0.
    for i,j in E:
        k=sum(s[x,y] for x,y in it.combinations(set(V)-{i,j},2))
        total+=ar[k]*math.acos(-Q[i,j]/math.sqrt(Q[i,i]*Q[j,j]))
    return total/(2*math.pi),math.sqrt(np.linalg.det(G)*16/5)
def exact():
    import sympy as sp
    for a in (sp.Rational(4,5),1,sp.Rational(6,5)):
        passed={m for m in set(reps.values()) if status(m,a)=='OK'}
        assert all((split(V,set(labels(m))) is not None)==(reps[m] in passed) for m in reps)
        count=0
        for m in passed:
            T=set(labels(m))
            D=sp.Matrix(5,5,lambda i,j:0 if i==j else -a if tuple(sorted((i,j))) in T else 1)
            for k in range(1,5):
                for F in it.combinations(V,k):
                    if any(e in T for e in it.combinations(F,2)):continue
                    f=sp.eye(5)[:,list(F)]
                    q=f*sp.ones(k,1)/k;M=-D/2
                    B=f[:,1:]-f[:,0]*sp.ones(1,k-1)
                    if k>1:M=M-M*B*(B.T*M*B).inv()*B.T*M
                    red=[u for u in V if u not in F and any(tuple(sorted((u,i))) in T for i in F)]
                    for L,sign in [(red,-1),([u for u in V if u not in F and u not in red],1)]:
                        for i,j in it.product(L,repeat=2):
                            assert sign*((sp.eye(5)[:,i]-q).T*M*(sp.eye(5)[:,j]-q))[0]>0
                    count+=1
        print(a,sorted(passed),count,flush=True)
if __name__=='__main__':
    exact()
    masks=[1,3,7,15,54,126]
    with open('angle.dat','x') as out:
        for a in [.8,1.,1.2]:
            c=[coefficients(m,a) for m in masks]
            for m in range(1024):
                if reps[m] in masks:assert np.allclose(c[masks.index(reps[m])],coefficients(m,a),rtol=1e-12,atol=1e-12)
            print(a,math.sqrt(a*(4-a)/3),math.sqrt((4*a-1)/3),*(z for row in c for z in row),file=out)
