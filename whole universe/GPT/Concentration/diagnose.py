from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations as C
import numpy as np
import csv
base=Path('../Local mixing')
def read(p):
    return np.genfromtxt(p,delimiter=',',names=True)
def paths(n,r):
    return [base/f'u512_{s}_{n}_{r}' for s in ['thin','warm','spread']]
def data(n,r):
    return np.array([read(p.with_suffix('.csv'))[n//40+1:] for p in paths(n,r)])
def stats(a):
    h=a['concentration'];s=a['share'];other=(h-(s/5)**2)/(1-s/5)**2
    test=(a['N4']>=610)&(a['N4']<=680)
    for group in [s<=.15,s>=.19]:
        mask=test&group
        if mask.any():
            print(mask.sum(),*[round(x[mask].mean(),5) for x in [s,a['N4'],a['N0'],h,other,a['distance'],a['noninteger']]])
    print('corr conditional',np.corrcoef(s[test],other[test])[0,1])
def scan(p):
    K=set();ct=Counter();N=defaultdict(set);P=defaultdict(set)
    L={}
    for row in np.loadtxt(p,dtype=int).tolist():
        x=tuple(sorted(row[:5]));ct.update(x);K.add(x)
        for (i,j),v in zip(C(row[:5],2),row[5:]):L[i,j]=v;L[j,i]=-v
        for a in x:
            N[a].update(set(x)-{a})
            P[tuple(v for v in x if v!=a)].add(a)
    top=ct.most_common()[0][0]
    neck=[]
    for t in P:
        for a in set.intersection(*(N[b] for b in t)):
            if a<t[3] or a in P[t]:continue
            if all(u in P for u in C(t+(a,),4)):
                neck.append(t+(a,))
    return K,ct,P,L,neck
if __name__=='__main__':
    for n,r in [(32000,0),(16000,1)]:
        stats(data(n,r))
        for stem in paths(n,r):
            for m in [n//2,n]:scan(Path(str(stem)+f'_{m}.txt'))
