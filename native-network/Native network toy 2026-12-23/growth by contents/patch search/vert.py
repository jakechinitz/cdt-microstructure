# At every point of space: which loop lengths meet there? Claim: never exactly one or two lengths that are not multiples of 6.
import sys,itertools
from collections import Counter
import chk
from chk import load,PERM,INV,M
def lens_at_points(s):
    n=len(s)//4;back={(b,PERM[g][p]):(a,p) for (a,p),(b,g) in s.items()};f=list(range(20*n))
    def fnd(x):
        while f[x]!=x: f[x]=f[f[x]];x=f[x]
        return x
    for (a,r),(b,g) in s.items():
        G=PERM[g];q=G[r]
        for i in range(4):
            if i!=r: f[fnd(10*a+i)]=fnd(10*(n+b)+M[q][G[i]]);f[fnd(10*a+M[r][i])]=fnd(10*(n+b)+G[i])
    seen=set();pt={}
    for c in range(2*n):
        for i,pv,l in itertools.permutations(range(4),3):
            x=(c,i,pv,l)
            if x in seen: continue
            cyc=[]
            while x not in seen:
                seen.add(x);cyc.append(x);c0,i0,p0,l0=x;r=6-i0-p0-l0
                if c0<n: b,g=s[c0,r];G=PERM[g];x=(n+b,G[r],G[i0],G[l0])
                else: a,p=back[c0-n,r];G=INV[s[a,p][1]];x=(a,p,G[i0],G[l0])
            # edge (in=i, pivot, l): lies on faces i(entered) and r(left): segment midpoint(i,r) to corner? take both candidate ends consistently
            c0,i0,p0,l0=cyc[0];r=6-i0-p0-l0
            yield_=None;pt.setdefault(('e',min(cyc)),(len(cyc),c0,i0,r,p0,l0))
    return pt,fnd,n
def types(s):
    pt,fnd,n=lens_at_points(s);best=None
    for corner in (0,1): # which of the two remaining labels is the corner end of the edge
        V={}
        for k,(L,c,i,r,p,l) in pt.items():
            t=(p,l)[corner];u=fnd(10*c+t);w=fnd(10*c+M[i][r]);V.setdefault(u,[]).append(L);V.setdefault(w,[]).append(L)
        yield V
for fn in sys.argv[1:] or []:
    pass
if __name__=='__main__':
    import glob
    tot=[Counter(),Counter()];bad=[0,0];N=0
    for fn in ['/tmp/legal/w1','/tmp/legal/o_S0','/tmp/legal/o_P0','/tmp/legal/o_L6_0','/tmp/legal/o_A.776','/tmp/legal/o_B0','/tmp/legal/o_M0','/tmp/legal/o_c1','/tmp/legal/time/o_f5']:
        s=load(fn)
        for k,V in enumerate(types(s)):
            # each edge is met twice (both directions): lengths doubled
            for u,ls in V.items():
                ls=sorted(ls)[::2];nt=sum(x%6!=0 for x in ls);tot[k][nt]+=1
            # Euler check: sum of lengths = 6t, edges = 2 + t/2
        N+=1
    print('webs',N);print('non-six-multiple edges per point, reading 1:',sorted(tot[0].items()));print('reading 2:',sorted(tot[1].items()))
