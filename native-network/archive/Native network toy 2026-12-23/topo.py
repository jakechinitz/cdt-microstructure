# Independent check of overall shape: first homology of the space dual to a slice. Flat periodic box must give 3 for every prime.
import numpy as np, itertools, sys
from collections import Counter
L=4;n=L**3
PERM=[p for p in itertools.permutations(range(4)) if sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))%2==0]
INV=[tuple(p.index(i) for i in range(4)) for p in PERM]
def flat():
    s={}
    for a in range(n):
        X,Y,Z=a%L,a//L%L,a//L//L
        for j in range(4):
            x,y,z=(X+(j==1))%L,(Y+(j==2))%L,(Z+(j==3))%L;s[a,j]=(x+L*(y+L*z),0)
    return s
def loops(s):
    back={(b,PERM[g][p]):(a,p) for (a,p),(b,g) in s.items()};rows=[];seen=set()
    for c in range(2*n):
        for st in itertools.permutations(range(4),3):
            x=(c,)+st
            if x in seen: continue
            v=np.zeros(4*n,dtype=np.int64);ln=0
            while x not in seen:
                seen.add(x);c0,i,pv,l=x;r=6-i-pv-l;ln+=1
                if c0<n: b,g=s[c0,r];G=PERM[g];v[4*c0+r]+=1;x=(n+b,G[r],G[i],G[l])
                else: a,p=back[c0-n,r];G=INV[s[a,p][1]];v[4*a+p]-=1;x=(a,p,G[i],G[l])
            rows.append(v)
    return np.array(rows)
def rank(M,p):
    M=M%p;M=M[np.any(M,axis=1)];r=0
    for c in range(M.shape[1]):
        k=np.nonzero(M[r:,c])[0]
        if len(k)==0: continue
        k=k[0]+r;M[[r,k]]=M[[k,r]];M[r]=M[r]*pow(int(M[r,c]),-1,p)%p
        o=np.nonzero(M[:,c])[0];o=o[o!=r];M[o]=(M[o]-np.outer(M[o,c],M[r]))%p;r+=1
        if r==len(M): break
    return r
def b1(s): M=loops(s);return tuple(4*n-(2*n-1)-rank(M,p) for p in(10007,2,3))
def mul(f,g): return PERM.index(tuple(PERM[f][PERM[g][i]] for i in range(4)))
if __name__=="__main__":
    f=flat();print("flat (big prime, 2, 3):",b1(f))
    C=Counter()
    for p in range(4):
        for h in range(1,12):
            if PERM[h][p]==p: s=dict(f);s[0,p]=(f[0,p][0],h);C[b1(s)]+=1
    print("single turns:",dict(C))
    C=Counter();rng=np.random.default_rng(1)
    back={(b,p):a for (a,p),(b,g) in f.items()}
    opts=[]
    for p in range(4):
        for sp in range(4):
            if sp==p: continue
            for u in range(4):
                if u==sp: continue
                a2=back[f[0,sp][0],u]
                for p2 in range(4):
                    if p2==u: continue
                    for h in range(12):
                        if PERM[h][p]!=p2: continue
                        for h2 in range(12):
                            if PERM[h2][p2]==p: opts.append((p,a2,p2,h,h2))
    for k in rng.choice(len(opts),60,replace=False):
        p,a2,p2,h,h2=opts[k];s=dict(f);s[0,p]=(f[a2,p2][0],h);s[a2,p2]=(f[0,p][0],h2);C[b1(s)]+=1
    print("60 random swaps of",len(opts),":",dict(C))
    if len(sys.argv)>1:
        D={}
        for l in open(sys.argv[1]): t,a,p,b,g=map(int,l.split());D.setdefault(t,{})[a,p]=(b,g)
        for t in sorted(D)[::4]: print("resting state, slice",t,b1(D[t]))
