# Independent check: paste a found ball into flat space; recount points, loops, tunnels and twisted pockets from scratch.
import numpy as np, itertools, sys, re
from collections import Counter
sys.path.insert(0,'/tmp/net')
from topo import PERM,INV,rank
M=[[0,4,5,6],[4,0,7,8],[5,7,0,9],[6,8,9,0]]
FACE={}
def flat(L):
    s={}
    for a in range(L**3):
        X,Y,Z=a%L,a//L%L,a//L//L
        for j in range(4): s[a,j]=((X+(j==1))%L+L*((Y+(j==2))%L+L*((Z+(j==3))%L)),0)
    return s
def analyse(s):
    n=len(s)//4;back={(b,PERM[g][p]):(a,p) for (a,p),(b,g) in s.items()};assert len(back)==4*n
    rows=[];seen=set();H=Counter()
    for c in range(2*n):
        for st in itertools.permutations(range(4),3):
            x=(c,)+st
            if x in seen: continue
            v=np.zeros(4*n,dtype=np.int64);ln=0
            while x not in seen:
                seen.add(x);c0,i,pv,l=x;r=6-i-pv-l;ln+=1
                if c0<n: b,g=s[c0,r];G=PERM[g];v[4*c0+r]+=1;x=(n+b,G[r],G[i],G[l])
                else: a,p=back[c0-n,r];G=INV[s[a,p][1]];v[4*a+p]-=1;x=(a,p,G[i],G[l])
            rows.append(v);H[ln]+=1
    f=list(range(20*n))
    def fnd(x):
        while f[x]!=x: f[x]=f[f[x]];x=f[x]
        return x
    for (a,r),(b,g) in s.items():
        G=PERM[g];q=G[r]
        for i in range(4):
            if i==r: continue
            f[fnd(10*a+i)]=fnd(10*(n+b)+M[q][G[i]]);f[fnd(10*a+M[r][i])]=fnd(10*(n+b)+G[i])
    V=len({fnd(x) for x in range(20*n)});E=sum(H.values())//2;A=np.array(rows)
    dist=all(len({s[a,p][0] for p in range(4)})==4 for a in range(n))
    return dict(cells=2*n,points=V,loops=E,torn=V!=E-2*n,tunnels=tuple(4*n-(2*n-1)-rank(A,p) for p in (10007,2,3,5)),lengths={k:H[k]//2 for k in sorted(H)},four_distinct_neighbours=dist)
def perm_from(ra,rb,sh):
    G=[None]*4;G[ra]=rb
    for i in (0,2,4):
        t=FACE[ra][i];m=FACE[rb][(sh-i+1)%6]
        z=[k for k in range(4) if k!=rb and M[rb][k]==m][0];G[t]=z
    t={0:1,1:0,2:2,3:3};return PERM.index(tuple(t[x] for x in G))   # B is the mirror kind: relabel by one swap
def parse(fn,tag):
    out=[]
    for l in open(fn):
        w=l.split()
        if w[0]=='FACE': FACE[int(w[1])]=list(map(int,w[2:]))
        elif w[0]=='BALL' and w[1]==tag:
            k=int(w[3]);i=w.index('first');opens=[tuple(map(int,x.split(':'))) for x in w[5:i]];gl=[tuple(map(int,x.split(','))) for x in w[i+3:]]
            out.append((k,opens,gl))
    return out
def web(ball):
    k,opens,gl=ball;kind={};adj={}
    for a,fa,b,fb,sh in gl: adj.setdefault(a,[]).append(b);adj.setdefault(b,[]).append(a)
    # kind: opposite across every joint; cell 0 kind fixed below
    kind={0:0};q=[0]
    for x in q:
        for y in adj.get(x,[]):
            if y not in kind: kind[y]=1-kind[x];q.append(y)
            assert kind[y]==1-kind[x]
    return kind
if __name__=='__main__':
    fn=sys.argv[1];P=parse(fn,'pillow');print("flat",analyse(flat(4)))
    res=Counter()
    for ball in P:
        k,opens,gl=ball
        for flip in (0,1):
            kind=web(ball)
            if flip: kind={x:1-v for x,v in kind.items()}
            idx={};c=[0,0]
            for x in range(k): idx[x]=c[kind[x]];c[kind[x]]+=1
            if c[0]!=c[1]: continue
            inner={}
            for a,fa,b,fb,sh in gl:
                if kind[a]==0: inner[idx[a],fa]=(idx[b],perm_from(fa,fb,sh))
                else:  # joint stored as (first, second): invert
                    G=PERM[perm_from(fb,fa,(sh)%6)];inner[idx[b],fb]=(idx[a],PERM.index(G))
            oa=[(idx[x],f) for x,f in opens if kind[x]==0];ob=[(idx[x],{0:1,1:0}.get(f,f)) for x,f in opens if kind[x]==1]
            if len(oa)!=1: continue
            f0=flat(4);n=64;good=[]
            for g1 in range(12):
                if PERM[g1][0]!=ob[0][1]: continue
                for g2 in range(12):
                    if PERM[g2][oa[0][1]]!=0: continue
                    s=dict(f0);b0=f0[0,0][0]
                    for (a,f),(b,g) in inner.items(): s[n+a,f]=(n+b,g)
                    s[0,0]=(n+ob[0][0],g1);s[n+oa[0][0],oa[0][1]]=(b0,g2)
                    r=analyse(s);good.append((r['torn'],r['tunnels'],r['points']-128,r['loops']-256,tuple(sorted(r['lengths'].items())),r['four_distinct_neighbours']))
            ok=[g for g in good if not g[0] and g[1]==(3,3,3,3)]
            res['ball %d flip %d: '%(P.index(ball),flip)+('LEGAL in %d of %d turnings'%(len(ok),len(good)))]+=1
            if ok and flip==0: print("ball",P.index(ball),"added cells",k,"| new points, new loops",ok[0][2:4],"| lengths",ok[0][4],"| distinct neighbours",ok[0][5])
    for x in sorted(res): print(x)
