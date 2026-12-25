"""Necessary vertex-link test for the H.9a inversion cage interpretation of net3/4.
Reads only recorded networks and log summaries. No simulation or fit.
"""
from growth import graph,rot,inv,tri,unpack,out,trace
from itertools import combinations,permutations
from collections import Counter
from pathlib import Path
import math,re
ports=range(4)
mid={pq:4+k for k,pq in enumerate(combinations(ports,2))}
def m(p,q):return mid[tuple(sorted((p,q)))]
edges=[(a,b,c) for a,b in combinations(ports,2) for c in ports if c not in (a,b)]
def edge(a,b,c):return edges.index((min(a,b),max(a,b),c))
def face(r,g):
    G=rot[g]
    vs=[];es=[]
    for i in ports:
        if i==r:continue
        vs.extend([(i,m(G[r],G[i])),(m(r,i),G[i])])
        for j in ports:
            if j==r or j==i:continue
            es.append((edge(r,i,j),edge(G[r],G[j],G[i])))
    assert len(set(dict(vs).values()))==len(vs)==6
    assert len(set(dict(es).values()))==len(es)==6
    return vs,es
maps={(r,g):face(r,g) for r in ports for g in range(12)}
for g,G in enumerate(rot):
    for i,j,l in tri:
        r=6-i-j-l
        vs,es=maps[r,g]
        u,v,w=G[r],G[i],G[l] # net3/4.step
        s=6-u-v-w
        assert dict(es)[edge(i,r,j)]==edge(u,s,v)
        assert {dict(vs)[m(i,r)],dict(vs)[j]}=={m(u,s),v}
        vs2,es2=maps[G[r],rot.index(inv[g])]
        assert all(dict(vs2)[b]==a for a,b in vs) and all(dict(es2)[b]==a for a,b in es)
class Join:
    def __init__(self,size):self.p=list(range(size))
    def find(self,x):
        p=self.p
        while x!=p[x]:p[x]=p[p[x]];x=p[x]
        return x
    def glue(self,x,y):
        x=self.find(x);y=self.find(y)
        if x!=y:self.p[x]=y
def links(raw,cycles=None):
    unpack(raw)
    n=len(raw)//4;C=2*n
    vert=Join(C*10);ed=Join(C*12)
    for ix,val in enumerate(raw):
        a,p=divmod(ix,4)
        b,g=divmod(val,12);b+=n
        vs,es=maps[p,g]
        for u,v in vs:vert.glue(10*a+u,10*b+v)
        for u,v in es:ed.glue(12*a+u,12*b+v)
    T=Counter(vert.find(10*a+i) for a in range(C) for i in ports)
    assert set(T)=={vert.find(i) for i in range(10*C)}
    ends={}
    for a in range(C):
        for k,(p,q,j) in enumerate(edges):
            e=ed.find(12*a+k)
            u=vert.find(10*a+j);v=vert.find(10*a+m(p,q))
            if a>=n:u,v=v,u
            assert u!=v and ends.setdefault(e,(u,v))==(u,v)
    V=len(T);E=len(ends)
    if cycles is not None:assert 2*E==cycles
    D=Counter(z for pair in ends.values() for z in pair)
    assert all(t%2==0 for t in T.values())
    chi=[D[i]-t//2 for i,t in T.items()]
    assert sum(chi)==2*(E-C)
    bad=sum(x!=2 for x in chi)
    return V,E,V-E+C,bad,min(chi)
def flat_raw(tube=False):
    return [12*(b-64) for row in graph(4,tube)[:64] for b in row]
def moves(raw):
    for p in ports:
        for h in range(1,12):
            if rot[h][p]==p:
                v=raw.copy();v[p]+=h
                yield 'turn',v
    for s,u in permutations(ports,2):
        a2=raw[u::4].index(raw[s])
        for p,q in ((p,q) for p in ports if p!=s for q in ports if q!=u):
            for h,G in enumerate(rot):
                if G[p]!=q:continue
                v=raw.copy();z=4*a2+q
                v[p]=raw[z]+h;v[z]=raw[p]+rot.index(inv[h])
                yield 'swap',v
def main():
    print('V E chi_space bad_links min_chi_link')
    f=flat_raw()
    for tube in (False,True):print('tube' if tube else 'diamond',links(flat_raw(tube),512))
    tests=Counter()
    for kind,v in moves(f):tests[kind,links(v,2*(256-(4 if kind=='turn' else 6)))]+=1
    print('single moves',tests)
    print('Recorded net3 slices, 128 cells. ALL or END, number, E<=128, chi_space!=0, bad links present, min/max E, min/max chi_space')
    for seed in (24121,24122):
        for b in (2,3,4,5):
            rows=[]
            for frame in trace(out/f'seed{seed}_b{b}.jsonl'):
                assert len(frame['ports'])==len(frame['cycles'])==12
                rows.extend(links(r,c) for r,c in zip(frame['ports'],frame['cycles']))
            for name,z in [('ALL',rows),('END',rows[-12:])]:
                V,E,X,B,L=zip(*z)
                print(seed,b,name,len(E),sum(e<=128 for e in E),sum(x!=0 for x in X),sum(i>0 for i in B),min(E),max(E),min(X),max(X))
    print('net4/4s log endpoints, T=24. At most how many slices can have E>=130?')
    folder=Path('../Native network toy 2026-12-23/logs')
    for key in ('k3','k3b','s3','k5','s5','k8','s8','k12'):
        line=(folder/(key+'.txt')).read_text().strip().splitlines()[-1]
        ratio=float(re.search(r'loops/cell ([\d.]+)',line)[1])
        upper=math.floor((ratio+0.0005)*128*24)
        # other slices have at least one hinge
        print(key,line.split()[0],ratio,upper,min(24,(upper-24)//129))
if __name__=='__main__':main()
