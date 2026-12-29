import sys,os,collections
from itertools import combinations
def load(f):
    K=[];S=set()
    for l in open(f):
        a=list(map(int,l.split()));p=a[:5];K.append(p)
        for (i,j),q in zip(combinations(range(5),2),a[5:]):
            if not q:S.add((min(p[i],p[j]),max(p[i],p[j])))
    return K,S
def run(f):
    K,S=load(f);walls=collections.defaultdict(list)
    for c,p in enumerate(K):
        for t in combinations(sorted(p),4):walls[t].append(c)
    sp={t for t in walls if all(e in S for e in combinations(t,2))}
    N=collections.defaultdict(set)
    for a,b in S:N[a].add(b);N[b].add(a)
    necks=set()
    for t in sp:
        for v in set.intersection(*(N[x] for x in t)):
            q=tuple(sorted(t+(v,)))
            if q not in necks and all(u in sp for u in combinations(q,4)):necks.add(q)
    cut={t for q in necks for t in combinations(q,4)};par=list(range(len(K)))
    def fd(x):
        while par[x]!=x:par[x]=par[par[x]];x=par[x]
        return x
    for t,(a,b) in walls.items():
        if t not in cut:par[fd(a)]=fd(b)
    r=collections.defaultdict(list)
    for i in range(len(K)):r[fd(i)].append(i)
    c=sorted((len(x) for x in r.values()),reverse=True);n=len(K)
    # share of the biggest part that touches its own busiest point
    B=max(r.values(),key=len);h=collections.Counter(v for i in B for v in K[i]).most_common(1)[0][1]
    print('%-14s pieces %4d necks %3d parts %3d | largest %3.0f%% next %2.0f%% %2.0f%% | parts over 10%%: %d | largest part: %d pieces, its busiest point holds %.0f%%'%(os.path.basename(f),n,len(necks),len(c),100*c[0]/n,100*(c[1] if len(c)>1 else 0)/n,100*(c[2] if len(c)>2 else 0)/n,sum(x>=.1*n for x in c),c[0],100*h/len(B)))
for f in sys.argv[1:]:run(f)
