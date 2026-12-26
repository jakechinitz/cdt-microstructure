"""Test a delayed sheet by enumerating ordered simplex vertices in lifted coordinates."""
from itertools import product,permutations,combinations
from collections import defaultdict,Counter
import numpy as np
def e(x,k):return tuple(v+(j==k) for j,v in enumerate(x))
def post(x):return min(x[:3])>=0
def lift(x):
    return e(x,3) if (x[3]>0 and post(x)) else x
def fill(a):
    if a[3]!=0:
        for p in permutations(range(4)):
            s=[a]
            for i in p:s.append(e(s[-1],i))
            yield tuple(map(lift,s))
    else:
        for p in permutations(range(3)):
            s=[a]
            for i in p:s.append(e(s[-1],i))
            c=list(map(lambda x:e(x,3),s))
            b=list(map(lift,c))
            for i in range(4):
                yield tuple(s[:i+1]+c[i:])
                if c[i]!=b[i]:yield tuple(c[:i+1]+b[i:])
def wallcheck(faces):
    c=Counter();ex={}
    for f,ab in faces.items():
        if len(ab)!=2:continue
        a,b=sorted(map(sum,ab))
        lo,hi=sum(f[0]),sum(f[-1])
        typ='ok' if a<lo and b>hi else 'both_before' if b<lo else 'both_after' if a>hi else 'one_end' if a<lo or b>hi else 'side'
        key=(hi-lo,typ)
        c[key]+=1
        ex.setdefault(key,(f,ab))
    print(c)
    for k in sorted(ex):
        if k[1] not in ('ok','side'):print(k,ex[k])
def check():
    faces=defaultdict(list)
    g=Counter()
    for a in product(range(-2,3),repeat=4):
        for s in fill(a):
            for j in range(5):faces[s[:j]+s[j+1:]].append(s[j])
            steps=np.diff(s,axis=0)
            g[tuple(int(i) for i in steps.sum(axis=1))]+=1
    print(g,Counter(map(len,faces.values())))
    wallcheck(faces)
if __name__=='__main__':check()
