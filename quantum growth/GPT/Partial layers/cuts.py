"""Number of extra arrows crossing a clock cut. Also compute changes in event counts.
Work in the infinite regular background by enumerating only changed arrows.
For a cut through t <= T, every changed OLD endpoint has nonnegative
coordinates and ordinary tick <= T (or is the head at T+1).
"""
from itertools import product
from collections import Counter
import numpy as np
sites=list(product(range(2),repeat=3))
pairs=[(i,j) for i,a in enumerate(sites) for j,b in enumerate(sites)
       if all(u<=v for u,v in zip(a,b)) and sum(b)==sum(a)+1]
def profile(m,T=8):
    return [sum((m>>i&1)*(m>>j&1) for i,j in pairs if sum(sites[i])+1==t)
            for t in range(T+1)]
def count(m,T=8):
    S={c for i,c in enumerate(sites) if m>>i&1}
    changes=Counter()
    events=Counter()
    delayed=set()
    for c in S:
        events[sum(c)+1]+=1
        for v in product(range(T+1),repeat=4):
            if sum(v)>T:continue
            delayed.add((1+v[0],)+tuple(a+b for a,b in zip(c,v[1:])))
    # Enumerate both endpoints (including negative-coordinate predecessors).
    affected=set()
    for v in delayed:
        if sum(v)>T:continue
        events[sum(v)]-=1
        events[sum(v)+1]+=1
        for f in range(4):
            affected.add((v,f))
            affected.add((v[:f]+(v[f]-1,)+v[f+1:],f))
    for v,f in affected:
        u=v[:f]+(v[f]+1,)+v[f+1:]
        changes[sum(v)]-=1
        a=sum(v)+int(v in delayed)
        b=sum(u)+int(u in delayed)
        if f==0 and v[0]==0 and v[1:] in S:
            segments=[(a,a+1),(a+1,b)]
        else:
            segments=[(a,b)]
        for s,e in segments:
            assert e>s
            for t in range(s,e):changes[t]+=1
    for c in S:
        for f in range(3):
            u=c[:f]+(c[f]+1,)+c[f+1:]
            if u in S:changes[sum(c)+1]+=1
    return [changes[t] for t in range(T+1)],[events[t] for t in range(T+1)]

if __name__=='__main__':
    import csv
    with open('cut_profiles.csv','x',newline='') as out:
        w=csv.writer(out)
        w.writerow(['mask']+['excess_links_'+str(t) for t in range(9)]+['event_change_'+str(t) for t in range(9)])
        for m in range(256):
            links,events=count(m)
            assert links==profile(m)
            w.writerow([m]+links+events)
            if m in [1,3,105,255]:print(m,links,events)
