import vert
from vert import *
from collections import Counter
ex=Counter();tab=Counter();eu=0;tot=0
for fn in ['/tmp/legal/w1','/tmp/legal/o_S0','/tmp/legal/o_P0','/tmp/legal/o_L6_0','/tmp/legal/o_A.776','/tmp/legal/o_B0','/tmp/legal/o_M0','/tmp/legal/o_c1','/tmp/legal/time/o_f5','/tmp/legal/o_T135','/tmp/legal/o_T155','/tmp/legal/o_A1.164','/tmp/legal/o_B1.164']:
    s=load(fn);p=chk.pts(s)[0]
    V=next(types(s))
    for u,ls in V.items():
        ls=sorted(ls)[::2];nt=[x for x in ls if x%6];tot+=1;eu+=(sum(ls)%6!=0)
        if len(nt)==2: ex[(fn.split('/')[-1],'pinched' if p else 'strict',tuple(ls))]+=1
        tab[len(nt)]+=1
print('points',tot,'length sums not a multiple of 6:',eu);print(sorted(tab.items()))
for k,v in ex.items(): print(k,v)
