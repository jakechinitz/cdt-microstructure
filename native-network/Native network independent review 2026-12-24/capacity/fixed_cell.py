"""Can an unchanged tetrahedral record survive a change of partner with a
different old label? Use a real switch and the strict shared-label model only.
"""
from beginning_audit import M,en,swaps,ix,point,web
from route_symmetry import switched
from itertools import product,combinations
from collections import Counter
def run():
    s=M[en];m,j=next((m,j) for m,j in swaps[en] if ix[j]==3)
    E=switched(s,m);r,t=m[:2],m[2:4]
    edges={k:(k[0],10+b) for k,(b,g) in s.items()}
    A,B=edges[r];C,D=edges[t]
    assert (E[r][0],E[t][0])==(D,B)
    print('move',m,'web',en,'to',j,'A B C D',A,B,C,D)
    colors=set(range(7));k0=3
    others=[k for k in sorted(s) if k not in (r,t)]
    def legal(c,after):
        labels=[set() for _ in range(20)]
        for k in s:
            a,b=edges[k]
            if after:b=E[k][0]
            for v in (a,b):labels[v].add(c[k])
        return all(len(x)==4 for x in labels)
    for trial in range(400):
        from random import Random
        R=Random(trial)
        used=[set() for _ in range(20)]
        vals={}
        order=others.copy();R.shuffle(order)
        for k in order:
            a,b=edges[k]
            options=sorted(colors-used[a]-used[b])
            assert options
            if a==A and k0 in options and len(options)>1:options.remove(k0)
            x=R.choice(options)
            used[a].add(x);used[b].add(x);vals[k]=x
        if k0 in used[A]|used[B]|used[D]:continue
        before=colors-used[C]-used[D]
        after=colors-used[C]-used[B]
        if len(before)==len(after) or not ((before&after)-{k0}):continue
        y=min((before&after)-{k0})
        vals[r]=k0;vals[t]=y
        assert legal(vals,False) and legal(vals,True)
        print('unaffected three labels for A B C D',[[v-3 for v in sorted(used[i])] for i in (A,B,C,D)])
        print('active old shared labels',k0-3,y-3,'new shared labels',k0-3,y-3)
        print('allowed second label before and after',sorted(x-3 for x in before),sorted(x-3 for x in after))
        print('ordered by A-class cell, then local port, labels in -3..3')
        print([[vals[a,p]-3 for p in range(4)] for a in range(10)])
        # Equality is necessary when all original port records have to stay fixed.
        assert k0!=y
        break
    else:raise AssertionError
    # Local counts with arbitrary spectator triples. No claim about their web weights.
    S=[set(t) for t in combinations(colors,3)]
    hist=Counter((len(colors-sc-sd),len(colors-sc-sb)) for sb,sc,sd in product(S,repeat=3) if k0 not in sb|sd)
    print('B,C,D spectator triples with mark admissible at both partners',sum(hist.values()),'different dimensions',sum(n for (a,b),n in hist.items() if a!=b))
if __name__=='__main__':run()
