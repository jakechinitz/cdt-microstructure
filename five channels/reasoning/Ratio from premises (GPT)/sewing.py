"""Exact illustrations. Only cyclic joins change. Every slab is isomorphic."""
from sheet_check import *
from collections import Counter
from math import comb
sys.path.insert(0,str(home.parent/'Simplex without slices'))
import causal
D=12
perm={'I':(0,1,2,3,4),'R':(4,3,2,1,0),'S':(4,2,1,3,0)}
def build(word):
    curr=list(range(5));C=set()
    for t,letter in enumerate(word):
        p=perm[letter];curr=[p[v] for v in curr]
        for F in combinations(range(5),4):
            for i in range(4):
                v=[5*t+j for j in F[:i+1]]+[5*((t+1)%D)+p[j] for j in F[i:]]
                C.add(tuple(sorted(v)))
    assert curr==list(range(5))
    assert len(C)==240
    return C
def test(word):
    C=build(word)
    pairs={e for c in C for e in combinations(c,2)}
    T={e for e in pairs if e[0]//5!=e[1]//5}
    signed={e:1 if e[1]//5-e[0]//5==1 else -1 for e in T}
    for alpha in (1,7):
        ok,d=causal.check(C,T,alpha);assert ok=='ok' and not causal.clock_defects(C,d)
        assert len({d[e]*signed[e] for e in T})==1
    TT={f for c in C for f in combinations(c,4) if f[0]//5==f[3]//5}
    assert len(TT)==60 and set(Counter(g for f in TT for g in combinations(f,3)).values())=={2}
    assert set(Counter(v for f in TT for v in f).values())=={4}
    assert Counter(sum(z//5==c[0]//5 for z in c) for c in C)=={1:60,2:60,3:60,4:60}
    tri={f for c in C for f in combinations(c,3)}
    assert len(tri)==600
    deg=Counter(v for c in C for v in c)
    # Outgoing degrees are the intrinsic ranks 5,4,3,2,1. Signed automorphisms
    # must preserve rank and act by rotations on the sequence of spatial components.
    for j in range(60):
        assert sum(1 for k in range(60) if k//5==(j//5+1)%D and tuple(sorted((j,k))) in T)==5-j%5
    nrot=sum(word==word[j:]+word[:j] for j in range(D))
    assert nrot==1
    peaks=[max(deg[5*j+i] for i in range(5)) for j in range(D)]
    assert peaks==[20 if word[j-1]=='I' else 32 for j in range(D)]
    data=np.array([list(c)+[signed.get(e,0) for e in combinations(c,2)] for c in sorted(C)])
    m,_,_=one(data,D)
    assert any(np.array_equal(m,np.roll(peaks,k)) for k in range(D))
    print(word,peaks,'rotations',nrot,'alternating mode',abs(sum(v*(-1)**i for i,v in enumerate(peaks)))/sum(peaks))
    return sorted(deg.values())
if __name__=='__main__':
    w='RRRRSS'
    assert test(''.join(c+'I' for c in w))==test(w+'I'*6)
    print('Perfect alternation among uniform placements of six occupied slots:',2,comb(12,6))
