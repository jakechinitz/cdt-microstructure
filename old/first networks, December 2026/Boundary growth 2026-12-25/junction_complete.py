"""Try causal single-ancestor continuation by completing three known sides of each commuting square."""
from one_junction import *
from collections import defaultdict,Counter
def fill(lev,par,limit=13):
    p=par.copy()
    for step in range(20):
        wanted=defaultdict(set);bad=[]
        for a in np.flatnonzero((lev>=1)&(lev<=limit)):
            for i,j in combinations(range(4),2):
                if p[a,i]<0 or p[a,j]<0:continue
                x=p[p[a,i],j];y=p[p[a,j],i]
                if x>=0 and y>=0 and x!=y:bad.append((a,i,j,x,y))
                if x<0 and y>=0:wanted[p[a,i],j].add(y)
                if y<0 and x>=0:wanted[p[a,j],i].add(x)
        print(step,'forced',len(wanted),'conflicts',sum(len(y)>1 for y in wanted.values()),'complete failures',len(bad),'missing',sum((p[(lev>0)&(lev<=limit)]<0).sum(1)))
        if bad:print('first',bad[0])
        if not wanted or bad or any(len(v)>1 for v in wanted.values()):break
        assert all(lev[a]>lev[y] for (a,j),r in wanted.items() for y in r)
        for pos,req in wanted.items():p[pos]=next(iter(req))
    return p
if __name__=='__main__':
    l,p=build(1)
    y=10369
    x,b=p[y,:2];a=p[x,0];c=p[b,0]
    assert (x,a,b,c,p[c,0])==(31104,8640,8773,7044,5327)
    assert p[x,1]==-1 and p[a,1]==c and p[c,0]!=c
    q=fill(l,p,15)
    assert q[x,1]==c
    print('retest',run(l,q,'zero'))
