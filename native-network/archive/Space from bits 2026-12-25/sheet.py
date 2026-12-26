import numpy as np, itertools, random, sys, time
from pysat.solvers import Cadical153, Glucose4
import scipy.sparse as sp
from scipy.sparse.csgraph import shortest_path
# A web: list of neighbour lists. label 0 = doubled, 1 = above, -1 = below
def clauses(nb,anti=None):
    N=len(nb);z=lambda v:3*v+1;p=lambda v:3*v+2;m=lambda v:3*v+3;C=[]
    for v in range(N):
        C+=[[z(v),p(v),m(v)],[-z(v),-p(v)],[-z(v),-m(v)],[-p(v),-m(v)]]
        Q=nb[v]
        for u in Q:C.append([-p(v),-m(u)])
        for a,b in itertools.combinations(Q,2):C+=[[-z(v),-p(a),-p(b)],[-z(v),-m(a),-m(b)]]
        C+=[[-z(v)]+[p(u) for u in Q],[-z(v)]+[m(u) for u in Q]]   # exactly one above, one below => two doubled
        if anti is not None:
            w=anti[v];C+=[[-p(v),m(w)],[-m(v),p(w)],[-z(v),z(w)]]
    return C
def lab(model,N):
    return np.array([0 if model[3*v]>0 else (1 if model[3*v+1]>0 else -1) for v in range(N)])
def expand(nb,l):
    N=len(nb);new={};k=N
    for v in range(N):
        if l[v]==0:new[v]=k;k+=1
    out=[None]*k
    # old index = lower copy for doubled cells
    for v in range(N):
        if l[v]==0:
            out[v]=[u for u in nb[v] if l[u]<=0]+[new[v]]
            out[new[v]]=[(new[u] if l[u]==0 else u) for u in nb[v] if l[u]>=0]+[v]
        elif l[v]==1:out[v]=[(new[u] if l[u]==0 else u) for u in nb[v]]
        else:out[v]=list(nb[v])
    return out,new
def dist(nb):
    N=len(nb);r=np.repeat(np.arange(N),[len(q) for q in nb]);c=np.concatenate([np.array(q) for q in nb])
    return shortest_path(sp.csr_matrix((np.ones(len(r)),(r,c)),shape=(N,N)),unweighted=True)
