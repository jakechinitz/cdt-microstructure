"""Exact, deterministic static networks. No MCMC or run I/O.
Reproduce the identity-transport branch of net3.c step and full, also count
with an independent three-colour permutation. L<=8 fits its NM=512.
"""
from collections import Counter,deque
from itertools import permutations,combinations
from pathlib import Path
import hashlib
tri=list(permutations(range(4),3))
code={t:i for i,t in enumerate(tri)}
def graph(L,tube):
    n=L**3
    def row(i):
        if tube:return [(i+s)%n for s in (0,1,4,6)]
        return [i]+[i+d if (i//d)%L<L-1 else i-(L-1)*d for d in (1,L,L**2)]
    front=[[n+b for b in row(i)] for i in range(n)]
    back=[[None]*4 for j in range(n)]
    for i,f in enumerate(front):
        for p,b in enumerate(f):
            assert back[b-n][p] is None
            back[b-n][p]=i
    G=front+back
    assert all(len(set(f))==4 and all(G[v][p]==i for p,v in enumerate(f)) for i,f in enumerate(G))
    # No four-cycle even if counting cycles outside the transported word.
    assert all(len({G[v][q] for p,v in enumerate(f) for q in range(4) if q!=p})==12 for f in G)
    return G
def loops(G):
    # A and B use identity rotations. Incoming port on B is identical to A.
    step=[]
    for adj in G:
        for incoming,prev,left in tri:
            p=6-incoming-prev-left
            step.append(24*adj[p]+code[p,incoming,left])
    seen=bytearray(len(step))
    h=Counter()
    for s in range(len(step)):
        if seen[s]:continue
        at=s;cells=[]
        while not seen[at]:
            seen[at]=1
            cells.append(at//24)
            at=step[at]
        assert at==s and len(set(cells))==len(cells)
        h[len(cells)]+=1
    # Separate check of every ordered word from every A cell.
    for i in range(len(G)//2):
        for a,b,c in permutations(range(4),3):
            v=i
            for p in (a,b,c)*2:v=G[v][p]
            assert v==i
    assert h=={6:4*len(G)}
    return sum(h.values())//2
def volumes(G):
    q=deque([0])
    d={0:0}
    while q:
        i=q.popleft()
        for j in G[i]:
            if j not in d:
                d[j]=d[i]+1
                q.append(j)
    assert len(d)==len(G)
    hist=Counter(d.values())
    return [sum(hist[t] for t in range(k+1)) for k in range(max(hist)+1)]
def main():
    source=Path(__file__).resolve().parents[1]/'Native network toy 2026-12-23'/'net3.c'
    print('net3.c SHA256',hashlib.sha256(source.read_bytes()).hexdigest())
    print('L, cells, type, space loops, share6, time loops per boundary, log2 weight at 3:1 and T=12, diameter, balls r=0..8')
    for L in (4,6,8):
        for tube in (False,True):
            G=graph(L,tube)
            ns=loops(G)
            nt=2*len(G) # all bonds static with identity transport
            balls=volumes(G)
            if tube:
                for r in range(2,len(balls)//2):
                    assert balls[2*r]==min(L**3,12*r+1)+min(L**3,12*r-5)
            print(L,len(G),'tube' if tube else 'diamond',ns,1,nt,12*(3*ns+nt),len(balls)-1,balls[:9])
            if L==8:print('  even radii 2,4,6,8,10,12,14,16:',balls[2:17:2])
if __name__=='__main__':main()
