"""Independent finite integer enumeration. No numerical optimization and no one-bit intermediate assumption."""
from itertools import product
from functools import cache
import csv
DIRECTIONS=[-4,-3,-2,-1,1,2,3,4]
def bit(x,b):return (x>>b)&1
def sign(i):return 1 if i>0 else -1
def enumerate_stars(k,output):
    labels=range(1<<k)
    mask=range(1,(1<<(1<<k)))
    # Within a two-bit fibre, a diagonal alone is disconnected at shortest distance.
    masks=[x for x in mask if k!=2 or x not in (6,9)]
    def req(x,s):
        return {b:4-sum(bit(x,b^(1<<a)) for a in range(k) if bit(b,a)==int(s<0)) for b in labels if bit(x,b)}
    @cache
    def half(x,s):
        r=req(x,s)
        allowed=[y for y in masks if all(bit(y,b) for b,v in r.items() if v==4) and all(bit(x,b) for b,v in req(y,-s).items() if v==4)]
        return [lst for lst in product(allowed,repeat=4) if all(sum(bit(y,b) for y in lst)==v for b,v in r.items())]
    @cache
    def step(x,u,s,t):
        # For a neighbour of type u at direction s, possible types another step t away
        # given the centre of type x. If t goes back toward the centre's time,
        # one of the four positions is already filled by x.
        options=half(u,t)
        if t==-s:options=[q for q in options if q[0]==x]
        elif not any(q[0]==x for q in half(u,-s)):return frozenset()
        return frozenset(q[1] for q in options)
    def project(x,j):
        return frozenset(bit(b,j) for b in labels if bit(x,b))
    @cache
    def match(u,s,inputs):
        return any(all(y in v for y,v in zip(q,inputs)) for q in half(u,s))
    def arc(x,star):
        # Shared domain for each two-step site. Iterate necessary degree support to a fixed point.
        domain={}
        def key(i,j):return (min(i,j),max(i,j))
        for d in DIRECTIONS:
            for e in DIRECTIONS:
                if e<d:continue
                if e==-d:v=frozenset([x])
                else:v=step(x,star[d],sign(d),sign(e))&step(x,star[e],sign(e),sign(d))
                if not v:return False
                domain[d,e]=v
        changed=True
        while changed:
            changed=False
            for d in DIRECTIONS:
                for s in [-1,1]:
                    ix=[key(d,j*s) for j in range(1,5)]
                    v=tuple(domain[z] for z in ix)
                    ok=support(star[d],s,v)
                    if ok is None:return False
                    if ok!=v:
                        changed=True
                        for z,r in zip(ix,ok):domain[z]=r
        return True
    @cache
    def support(u,s,v):
        q=[q for q in half(u,s) if all(a in b for a,b in zip(q,v))]
        if not q:return None
        return tuple(map(frozenset,zip(*q)))
    rows=[]
    for x in masks:
        count=survive=defect=0;shapes=set()
        for lo,hi in product(half(x,-1),half(x,1)):
            count+=1
            star=dict(zip(DIRECTIONS,lo+hi))
            if not all(step(x,star[d],sign(d),sign(d)) for d in DIRECTIONS):continue
            if not all(step(x,star[d],sign(d),sign(e)) & step(x,star[e],sign(e),sign(d)) for d in DIRECTIONS for e in DIRECTIONS if d<e and d!=-e):continue
            if not arc(x,star):continue
            survive+=1
            dirs=[];bad=False
            for j in range(k):
                base=project(x,j)
                if len(base)==1:
                    v=next(iter(base))
                    if any(project(star[(2*v-1)*a],j)!=base for a in range(1,5)):bad=True
                else:
                    pos=[i for i in range(1,5) if project(star[i],j)=={1}]
                    neg=[i for i in range(1,5) if project(star[-i],j)=={0}]
                    if any(1 not in project(star[i],j) or 0 not in project(star[-i],j) for i in range(1,5)):bad=True
                    if len(pos)!=1 or pos!=neg:bad=True
                    dirs.append(tuple(pos))
            if x==15 and len(set(dirs))!=2:bad=True
            if x in (11,13) and len(set(dirs))!=1:bad=True
            if x in (7,14):bad=True
            if bad:defect+=1;shapes.add((lo,hi))
        row=[k,x,'/'.join(format(b,'0%db'%k) for b in labels if bit(x,b)),count,survive,defect]
        print(row,list(shapes)[:1],flush=True)
        output.writerow(row);rows.append(row)
    return rows
if __name__=='__main__':
    with open('stars_arc.csv','x',newline='') as f:
        out=csv.writer(f);out.writerow('bits mask fibre stars square_survivors possible_defects'.split())
        for k in [1,2]:enumerate_stars(k,out)
