"""Two time cones over the two complementary balls in the 4-cross-polytope boundary.
Counts and angle sums on the Euclidean alpha=7 branch of Q.11b."""
from itertools import combinations
from collections import Counter,defaultdict
import numpy as np, math
def central(m):
    signs=[0] if m==1 else list(range(1,16))
    return [tuple(i+4*((mask>>i)&1) for i in range(4)) for mask in signs]
def check(m):
    tets=central(m)
    faces=defaultdict(list)
    for j,t in enumerate(tets):
        for f in combinations(t,3):faces[f].append(j)
    ext={f for f,x in faces.items() if len(x)==1}
    assert ext==set(combinations(range(4),3))
    assert all(len(x)<=2 for x in faces.values())
    pairs=[tuple(x) for x in faces.values() if len(x)==2]
    assert len(pairs)==len(set(pairs))
    # Match the class of the single original cell at every old external bond.
    def color(t):return (sum(x>=4 for x in t)+(m==15))%2
    assert all(color(tets[x])!=color(tets[y]) for x,y in pairs)
    assert all(color(tets[faces[f][0]])==0 for f in ext)
    simplices=[t+(i,) for t in tets for i in (8,9)]
    facets=Counter(f for s in simplices for f in combinations(s,4))
    outer={f for f,k in facets.items() if k==1}
    assert max(facets.values())==2
    assert outer=={f+(i,) for f in ext for i in (8,9)}
    open_tris={g for f in outer for g in combinations(f,3)}
    S=np.ones((5,5))-np.eye(5)
    S[:4,4]=S[4,:4]=7
    G=(S[0,1:,None]+S[None,0,1:]-S[1:,1:])/2
    N=np.vstack((-np.ones(4),np.eye(4)))
    U=N@np.linalg.inv(G)@N.T
    vol=math.sqrt(np.linalg.det(G))/24
    rings=defaultdict(list)
    for a,b in combinations(range(5),2):
        angle=math.acos(-U[a,b]/math.sqrt(U[a,a]*U[b,b]))
        for s in simplices:
            h=tuple(s[j] for j in range(5) if j not in (a,b))
            rings[h].append(angle)
    table=Counter();action=0
    for h,angles in rings.items():
        n=3 if max(h)>=8 else 1
        delta=(math.pi if h in open_tris else 2*math.pi)-sum(angles)
        action+=n*delta
        table[n,h in open_tris,len(angles)]+=1
    print('central cells',m,'class counts',Counter(map(color,tets)),'new internal bonds',len(pairs))
    print('4-simplices',len(simplices),'external tets',len(outer),'hinges (count,boundary,wedges)',table)
    print('angle per triangle type', {i:next(x[0] for h,x in rings.items() if (max(h)>=8)==(i==3)) for i in (1,3)})
    print('sum N delta with exterior angles',action,'4-volume',len(simplices)*vol)
    return action,len(simplices)*vol
if __name__=='__main__':
    s0,v0=check(1);s1,v1=check(15)
    a=math.log(2)/(2*math.pi)*(s1-s0)
    print('log curvature weight difference',a,'volume difference',v1-v0,'ratio before volume',math.exp(a))
