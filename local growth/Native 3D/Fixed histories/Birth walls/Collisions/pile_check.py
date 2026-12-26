"""Reference test using sequential top-of-pile insertions on a plain graph.
The simultaneous builder uses old sheet reachability instead. Compare all four arrows.
"""
from direct import *
import random
from pathlib import Path
from datetime import datetime
def sequential(n,T,births):
    E={};ids={}
    for j in range(T+1):
        for a in product(range(n),repeat=3):
            x=a+(j,)
            ids[x]=(x,zero)
            E[x,zero]=[(tuple((d+(k==i))%n for k,d in enumerate(a))+(j+1,),zero) if j<T else None for i in I]
    for anchor,perm in births:
        for i in perm:
            def top(a):
                while E[a][i]!=None and E[a][i][1][i]:a=E[a][i]
                return a
            root=top(ids[anchor]);todo=[root];add={root}
            for a in todo:
                for k in I:
                    if k==i or E[a][k]==None:continue
                    b=top(E[a][k])
                    if b not in add:add.add(b);todo.append(b)
            Y={a:(a[0],inc(a[1],i)) for a in todo}
            for a in todo:
                e=E[a].copy()
                for k,b in enumerate(e):
                    if i==k or b is None:continue
                    z=E[b][i]
                    e[k]=z if z is not None and z[1][i] else Y[b]
                assert Y[a] not in E
                E[Y[a]]=e
            for a in todo:E[a][i]=Y[a]
    return E
if __name__=='__main__':
    n=4;T=25;o=(0,0,0,8);s=(2,1,3,11)
    rng=random.Random(915)
    with Path('pile_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f')+'.txt').open('x') as out:
        for seq in [[o],[o,s],[o,(1,0,0,9)],[o,o],[o,s,(1,0,1,10)]]:
            w=History(n,T,seq)
            got={(w.pts[a],i):w.pts[b] for (a,i),b in w.arrows.items() if w.pts[a][0][3]<T}
            for j in range(6):
                a=seq.copy();rng.shuffle(a)
                E=sequential(n,T,[(x,rng.choice(perms)) for x in a])
                ref={(p,i):r for p,e in E.items() for i,r in enumerate(e) if p[0][3]<T}
                if got!=ref:
                    print('mismatch',len(set(got.items())^set(ref.items())),next(iter(set(got.items())^set(ref.items()))))
                    raise ValueError('different arrows')
            print(seq,'6 shuffled orders each on',len(got),'arrows agree',file=out)
            print(seq,len(got),flush=True)
