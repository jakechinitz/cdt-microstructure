from pt import *
import strain as S
from collections import Counter
def movepts(s,m):
    a,p,a2,p2,k1,k2=m;P,t=points(s);b,g=s[a,p];b2,g2=s[a2,p2];q=PERM[g][p];q2=PERM[g2][p2];al=lambda x,y:[h for h in range(12) if PERM[h][x]==y]
    s2=dict(s);s2[a,p]=(b2,al(p,q2)[k1]);s2[a2,p2]=(b,al(p2,q)[k2]);P2,t2=points(s2);F=facepts(P,s,(a,p))|facepts(P,s,(a2,p2))
    # old slots whose point membership or size changed
    A={};B={}
    for x,v in P.items(): A.setdefault(v,set()).add(x)
    for x,v in P2.items(): B.setdefault(v,set()).add(x)
    old={frozenset(q):v for v,q in A.items()};new={frozenset(q) for q in B.values()};ch={v for q,v in old.items() if q not in new}
    return s2,ch<=F,len(ch),P2,t2
import random;random.seed(5)
for fn in ('/tmp/exact/p3x3x3','/tmp/irr/a5','/tmp/irr/g1'):
    s=load(fn);Mv=S.moves(s);z=[movepts(s,m)[1:3] for m in random.sample(Mv,min(60,len(Mv)))];print(fn.split('/')[-1],'swaps tested',len(z),'only points on the two faces change:',sum(a for a,_ in z),'| points changed',sorted(Counter(b for _,b in z).items()))
# P5: GPT's 54-cell example at points
f=load('/tmp/exact/f3x3x3');key=(0,0);P0,_=points(f);p=insert(f,key);six=facepts(P0,f,key);reps=[next(x for x in P0 if P0[x]==v) for v in six]
rows=[];P,t=points(p);rows.append(('inserted',[2-t[P[x]]/2 for x in reps]))
for m in S.moves(p):
    s2,_,_,P2,t2=movepts(p,m);allb=Counter(2-v//2 for v in t2.values());rows.append(('swap',[2-t2[P2[x]]/2 for x in reps],dict(allb)))
for r in rows: print(r)
print('old face points whose bend stays below zero in all webs:',sum(all(r[1][i]<0 for r in rows) for i in range(6)),'of 6')
