"""Do the six rim passages complement each other? Test all saved switches and joins."""
from same_switch import *
from face_clock_check import getdata
from geometry import label
from collections import Counter
import numpy as np
from scipy.linalg import expm
def ringdata(D):
    _,E,_,_=quotient(webD(D));a={}
    for i,r in D:
        if i<len(D)//8:
            a[i,r]={tuple(sorted((x,F[r][j-1]))):E((i,tuple(sorted((x,F[r][j-1]))))) for j,x in enumerate(F[r])}
    return a,len({v for z in a.values() for v in z.values()})
def masks(A,B,T,a,b):
    mask=[]
    for C in [A,B]:
        u=0
        for j,(pair,p) in enumerate(C[a].items()):
            q=C[b][tuple(sorted(label(T,x) for x in pair))]
            u|=int(p==q)<<j
        mask.append(u)
    return mask
def check(D,Y,cache,a,b):
    H,K=D[a][1],D[b][1];X,Z=Y[a][1],Y[b][1]
    T=mul(inv(K),X)
    assert T==mul(inv(Z),H) and T[a[1]]==b[1]
    A,n=cache;B,m=ringdata(Y)
    x,y=masks(A,B,T,a,b)
    e=len(set(A[a].values())&set(A[b].values()));f=len(set(B[a].values())&set(B[b].values()))
    assert e==x.bit_count() and f==y.bit_count() and x^y==63 and m-n==2*e-6
    return e,f,m-n
def run():
    for S,table in [(M,swaps),(B,{c:[(m,d) for m,d,_ in sw] for c,sw,_,_ in getdata()})]:
        z=Counter()
        for c,s in S.items():
            D=adj(s);cache=ringdata(D)
            for m,d in table[c]:z[check(D,switched(s,m),cache,m[:2],m[2:4])]+=1
        print('size',len(s)//2,'single counts',sum(z.values()),z)
    seed=L[next(iter(L))]
    for s in [seed,M[en]]:
        n=len(s)//4;t={(i+n,r):(b+n,g) for (i,r),(b,g) in seed.items()}
        A=s|t;D=adj(A);cache=ringdata(D)
        z=Counter()
        for a,b in product(s,[next(iter(t))]):
            for i,j in product(range(3),repeat=2):
                Y=switched(A,(*a,*b,i,j))
                if flat4(D,Y,a,b):z[check(D,Y,cache,a,b)]+=1
        print('size',len(s)//2,'joining at representative donor face',z)
def op():
    I=np.eye(64);C=I[::-1];P=np.diag([int(i in [0,63]) for i in range(64)])
    for r in [0.2,1,2]:
        K=(I-C)@(I+(r-1)*P);U=expm(-.37j*K)
        assert np.allclose(K,K.T) and np.allclose(U.conj().T@U,I)
        print('Rim ratio',r,'switch and join entries',K[1,62],K[0,63], 'reverse error',np.linalg.norm(U.conj().T@U-I))
if __name__=='__main__':op();run()
