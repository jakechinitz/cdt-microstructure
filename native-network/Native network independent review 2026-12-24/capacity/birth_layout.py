"""Develop the marked ten-cell cap and its first advancing layer."""
import numpy as np
from sew_spacetime import tet,old6,Assembly,make_complex
from collections import defaultdict,Counter
from itertools import combinations
from scipy.optimize import minimize
assert __debug__
rim=list(map(int,old6))
def labels():
    inc=defaultdict(set)
    for a,b,f,c in tet:
        for i in (a,b,f):inc[i].add(int(c)-40)
    missing=[next(i for i in range(5) if {i,k} not in inc.values()) for k in range(5,10)]
    S=[set() for i in range(50)]
    for i in range(5):
        S[40+i]={i};S[45+i]=set(range(5))-{missing[i]}
    for i in range(20):S[i]={k for k in inc[i] if k<5}
    for i in range(20,40):S[i]=[40+k for k in sorted(inc[i])]
    assert all(S[c]<=S[a]<=S[b] or S[c]<=S[b]<=S[a] or S[a]<=S[b]<=S[c] or S[b]<=S[a]<=S[c] for a,b,f,c in tet)
    return S
S=labels()
def seed():
    vec=np.zeros((5,4))
    vec[[0,4],2]=.5
    vec[[0,4],3]=[-1,1]
    for i in range(1,4):
        theta=(i-1)*2*np.pi/3
        vec[i-0]=[np.sqrt(8/9)*np.cos(theta),np.sqrt(8/9)*np.sin(theta),-1/3,0]
    q=np.zeros((51,4))
    for i,s in enumerate(S):
        if isinstance(s,set):q[i]=vec[list(s)].sum(axis=0)
    for i in range(20,40):q[i]=q[S[i]].mean(axis=0)
    return q

def simplex_sign(c):
    facets={}
    nxt=defaultdict(list)
    for i,r in enumerate(c):
        for j in range(len(r)):
            a=tuple(np.delete(r,j))
            b=tuple(sorted(a))
            v=(-1)**(j+sum(a[k]>a[l] for k,l in combinations(range(len(a)),2)))
            if b in facets:
                h,z=facets[b]
                nxt[h].append((i,-v*z));nxt[i].append((h,-v*z))
            else:facets[b]=i,v
    signs=np.zeros(len(c))
    signs[0]=1
    todo=[0]
    for i in todo:
        for j,v in nxt[i]:
            if signs[j]:assert signs[j]==signs[i]*v
            else:signs[j]=signs[i]*v;todo.append(j)
    assert all(signs)
    return signs
def rows():
    # Preserve exact prism order of sew_spacetime without regenerating the host.
    c=[]
    for k,t in enumerate(tet):
        row=sorted(t[:2])+list(t[2:])
        top=[i+51 if i!=20 or k<6 else 101 for i in row]
        for j in range(4):
            c.append(row[:j+1]+top[j:])
    return np.array([*c,*[list(t)+[50] for t in tet]])
c=rows()
sign=simplex_sign(c)
def det(Y,C=c):
    d=Y[C[:,1:]]-Y[C[:,0,None]]
    return np.linalg.det(d)
def init(flat=False):
    q=seed()
    Y=np.zeros((102,4))
    factor=np.ones(51)
    factor[[40,45]]=.4
    factor[20]=1
    Y[:51]=q*factor[:,None]
    Y[:51,3]+=1
    Y[:51,3]*=.5
    if flat:Y[rim,2]=0
    Y[51:,3]=1
    Y[np.array(rim)+51,:3]=Y[rim,:3]
    Y[71,2],Y[101,2]=.35,-.35
    # harmonic extension
    A=np.zeros((102,102))
    for t in c[:960:4,1:]:
        for i,j in combinations(t,2):A[i,j]=A[j,i]=1
    active=[j for j in range(51,101) if j-51 not in rim+[20]]
    L=np.diag(A.sum(axis=0))-A
    Y[active,:3]=np.linalg.solve(L[np.ix_(active,active)],-(L@Y)[active,:3])
    return Y
if __name__=='__main__':
    y=init()
    print(S,rim,y[rim])
    for flat in [True,False]:
        y=init(flat)
        v=det(y)*sign
        print(flat,Counter(np.sign(v[960:])),[Counter(np.sign(v[j:960:4]))for j in range(4)])
        for i in range(4):
            print('top',c[4*i+3,1:],y[c[4*i+3,1:]],v[4*i+3])
