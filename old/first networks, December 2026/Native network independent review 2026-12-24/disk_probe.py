"""Exploratory gluing test on a two-sided tiled disc removed from a three-sphere."""
from itertools import permutations,product
from collections import Counter
from cage_check import Join
from odd_homology import rankp
def pattern(sites):
    n=len(sites);m=6*n
    nextside=[];v=Join(2*m)
    for a,(x,y) in enumerate(sites):
        for i,(u,w) in enumerate([(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]):
            if (x+u,y+w) in sites:
                b=sites.index((x+u,y+w));j=(i+3)%6
                nextside.append(6*b+j)
                for z in (0,m):
                    v.glue(z+6*a+i,z+6*b+(j+1)%6)
            else:
                nextside.append(m+6*a+i)
                v.glue(6*a+i,m+6*a+i)
                v.glue(6*a+(i+1)%6,m+6*a+(i+1)%6)
    return nextside+[ (i+m)%(2*m) for i in nextside], [v.find(i) for i in range(m*2)]
def examine(sites):
    nxt,base=pattern(sites)
    n=len(sites);m=n*6
    for per in permutations(range(n)):
        for ts in product(range(0,6,2),repeat=n):
            if any(i==j and t==0 for i,(j,t) in enumerate(zip(per,ts))):continue
            match=[0]*(2*m)
            v=Join(2*m)
            for a,(b,t) in enumerate(zip(per,ts)):
                for i in range(6):
                    x=a*6+i;y=m+b*6+(i+t)%6
                    match[x]=y;match[y]=x;v.glue(base[x],base[y])
            V=len({v.find(w) for w in base})
            seen=set();rel=[]
            for x in range(m*2):
                if x in seen:continue
                word=[];i=x
                while i not in seen:
                    seen.add(i);seen.add(match[i])
                    word.append(1+i//6 if i<m else -1-match[i]//6)
                    i=nxt[match[i]]
                assert i==x
                rel.append(word)
            if V-len(rel)+n-1!=0:continue
            cols=[{i:w.count(i)-w.count(-i) for i in range(1,n+1)} for w in rel]
            if all(rankp(cols,p)==n for p in [2,3,5,7,11,13,17,19]):
                yield per,ts,rel
if __name__=='__main__':
    for sites in [[(0,0),(1,0),(0,1)],[(0,0),(1,0),(0,1),(1,1)],[(i,0) for i in range(4)],[(0,0),(1,0),(0,1),(-1,1)],[(0,0),(1,0),(0,1),(-1,1),(-1,0)],[(0,0),(1,0),(0,1),(1,1),(2,0)]]:
        print(sites,next(examine(sites),None),flush=True)
