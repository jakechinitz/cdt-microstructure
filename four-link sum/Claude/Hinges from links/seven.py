# finite set of new events, all births on one family: place them on the sheet grid Z^3 (old events full, so side links only join new ones)
# search for any finite set whose every member has >=k of 6 side neighbours: peel members below k until nothing changes
import itertools,random
def peel(S,k):
    S=set(S);d=[(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
    while True:
        b=[p for p in S if sum((p[0]+x,p[1]+y,p[2]+z) in S for x,y,z in d)<k]
        if not b:return S
        S-=set(b)
box=lambda n:itertools.product(range(n),repeat=3)
for n in(2,3,5,9):print(n,'cube: survivors needing 5 links',len(peel(box(n),3)),' needing 7 links',len(peel(box(n),5)))
