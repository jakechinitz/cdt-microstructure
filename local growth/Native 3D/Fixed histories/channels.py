"""One conditional alternative. Independent four-channel wires may be mixed.
Never silently relax four DISTINCT neighbours."""
from verify import *
import numpy as np
from itertools import chain
def star(x):
    d=[tuple(int(i==j) for j in range(4)) for i in V[:4]]
    for order in permutations(d):
        p=[(0,)*4]
        for v in order:p.append(plus(p[-1],v))
        for z in p:yield F(plus(x,delta(z,u)) for u in p)
def peel(faces):
    complex_=set()
    for f in faces:
        for m in range(1,len(f)+1):complex_.update(F(g) for g in combinations(f,m))
    size=len(complex_)
    higher={s:set() for s in complex_}
    for f in complex_:
        if len(f)>1:
            for v in f:higher[f-{v}].add(f)
    def order(s):return -len(s),sorted(s)
    while True:
        opts=[f for f in complex_ if len(higher[f])==1]
        if not opts:break
        f=min(opts,key=order)
        g=next(iter(higher[f]))
        require(not higher[g])
        for h in (g,f):
            if len(h)>1:
                for x in h:higher[h-{x}].remove(h)
            complex_.remove(h)
    return [size,len(complex_)]
def make(r):
    t=r['times']
    a=tuple(map(tuple,r['alt']))
    A=F(r['shellA']);B=full-A
    tocoord=lambda u:vertex(a,*u)
    left={F(face(a,m)) for m in A}
    right={F(face(a,m)) for m in B}
    checks=[]
    for x in sorted(set().union(*left)):
        around=set(star(x))
        require(len(around)==120)
        current=(around-left)|{f for f in right if x in f}
        require(all(x in s for s in current))
        sides=[]
        for sign in (-1,1):
            halves={F(v for v in f if sign*(tick(v)-tick(x))>0) for f in current}
            sides.append(peel(halves))
        checks.append(dict(vertex=x,low=sides[0],high=sides[1]))
    links=lambda C:{tuple(sorted((tocoord(u),tocoord(v)),key=tick)) for u,v in primal(C,t)}
    before,after=links(A),links(B)
    switches=[]
    for a0,b0 in sorted(after-before,key=lambda e:tick(e[0])):
        # b0 is missing from a0's original targets. Use the other diagonal
        # of the now complete bipartite two-by-two to host the mixer.
        opts=[(a1,b1) for a1,b1 in before if (a0,b1) in before and (a1,b0) in before]
        require(len(opts)==1)
        a1,b1=opts[0]
        switches.append(dict(new=(a0,b0),old_pair=[(a0,b1),(a1,b0)],existing=(a1,b1)))
    require(len(set(tick(s['new'][0]) for s in switches))==len(switches))
    # Four outgoing wires per site, one per axis. Their end labels in the
    # ordinary web are one to one with the four incoming slots of each target.
    R=np.array([[1,1],[-1,1]],float)/np.sqrt(2)
    for s in switches:
        a0,b0=s['new'];a1,b1=s['existing']
        sources=[a0,a1]
        axes=[tuple(int(i==j) for j in range(4)) for i in range(4)]
        slots=[(u,plus(u,e)) for u in sources for e in axes]
        i,j=[slots.index(tuple(x)) for x in s['old_pair']]
        U=np.eye(8)
        U[np.ix_([i,j],[i,j])]=R
        require(np.max(abs(U.T@U-np.eye(8)))<1e-14)
        edges={(slots[h][0],slots[k][1]) for k,h in zip(*np.nonzero(U))}
        require(edges==set(slots)|{(a0,b0)})
        s.update(inverse_error=float(abs(U.T@U-np.eye(8)).max()),new_probability=float(abs(U[j,i])**2))
    return dict(base=base,rule=r,link_checks=checks,switches=switches,weight=delta_angles(A,B,t))
if __name__=='__main__':
    rows=enumerate_regular()
    candidates=[x for x in rows if x['size']==6 and x['fresh']==0 and x['new_primitive_links']==3]
    records=[make(x) for x in candidates]
    print('candidates',len(records))
    for i,r in enumerate(records):
        bad=[t for t in r['link_checks'] if t['low'][1]!=1 or t['high'][1]!=1]
        print(i,len(bad),r['weight'])
    pick=min(records,key=lambda r:sum(t['low'][1]+t['high'][1] for t in r['link_checks']))
    print(pick['link_checks'],pick['switches'])
    name='mixer_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f')+'.json'
    print(name)
    with open(name,'x') as f:json.dump(pick,f,indent=1)
