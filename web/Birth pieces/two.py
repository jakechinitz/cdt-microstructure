import sys,collections
from closed import Web
n=4
for name,T,spots in (('second after the first has healed',60,[(0,0,0,8),(1,2,0,26)]),('same tick, far apart',36,[(0,0,0,8),(2,2,0,8)]),('one tick later, at a neighbour',36,[(0,0,0,8),(1,0,0,9)]),('three ticks later, elsewhere',36,[(0,0,0,8),(2,1,3,11)]),('same event twice',36,[(0,0,0,8),(0,0,0,8)])):
    w=Web(n,T);done=0;msg='ok';fl=[]
    try:
        for c in spots:
            for j in range(4): fl.append(w.birth(w.ids[c],j,'up')['fail']); done+=1
    except SystemExit as e: msg=str(e)
    line=''
    if msg=='ok':
        t=w.ticks();W=collections.Counter()
        for v,f in w.P:
            for i in range(5): W[tuple(sorted(v[:i]+v[i+1:]))]+=1
        c=collections.Counter(t.values()); bad=sum(k>2 for k in W.values()); line=' walls with more than two pieces %d, events per tick at the end %s'%(bad,[c[k] for k in range(T-12,T-8)])
    print(name,'| unread',fl,'| sheets placed',done,'of 8 |',msg,line,flush=True)
