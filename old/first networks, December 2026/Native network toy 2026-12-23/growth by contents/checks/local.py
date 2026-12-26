# bend of every single cell in real webs: b = sum over its 12 edges of 1/(cells round the edge) - 2
import sys,itertools
from collections import Counter
sys.argv=['x'];sys.path.insert(0,'/tmp/mv')
import verify as V
from verify import PERM,INV
def load(fn):
    s={}
    for l in open(fn).read().split('\n')[1:]:
        if l:q=list(map(int,l.split()));s[q[0],q[1]]=(q[2],PERM.index(tuple(q[3:7])))
    return s
def bends(s):
    n=len(s)//4;back={(b,PERM[g][p]):(a,p) for (a,p),(b,g) in s.items()};b_=[-2.]*(2*n);seen=set();X=0
    for c in range(2*n):
        for st in itertools.permutations(range(4),3):
            x=(c,)+st
            if x in seen: continue
            cyc=[]
            while x not in seen:
                seen.add(x);c0,i,pv,l=x;r=6-i-pv-l;cyc.append(c0)
                if c0<n: b,g=s[c0,r];G=PERM[g];x=(n+b,G[r],G[i],G[l])
                else: a,p=back[c0-n,r];G=INV[s[a,p][1]];x=(a,p,G[i],G[l])
            for q in cyc: b_[q]+=.5/len(cyc)
            X+=.5
    return b_,X-2*n*2
for f in ['/tmp/legal/w0','/tmp/legal/w1','/tmp/legal/o_S0']:
    b,X=bends(load(f));print(f,'cells',len(b),'loops above flat',X,'sum of cell bends %.4f'%sum(b),'| positive part %.3f negative part %.3f'%(sum(x for x in b if x>0),sum(x for x in b if x<0)));print('   ',sorted(Counter(round(x,3) for x in b).items(),reverse=True)[:14])
# a whole extra layer: flat box 4x4x4 -> 4x4x5
def box(A,B,C):
    s={}
    for a in range(A*B*C):
        X,Y,Z=a%A,a//A%B,a//A//B
        for j in range(4): s[a,j]=((X+(j==1))%A+A*((Y+(j==2))%B+B*((Z+(j==3))%C)),0)
    return s
for d in [(4,4,4),(4,4,5)]: print(d,V.analyse(box(*d)))
