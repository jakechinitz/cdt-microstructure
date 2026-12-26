import sys,random,itertools,numpy as np
sys.argv=['x'];sys.path.insert(0,'/tmp/patch');sys.path.insert(0,'/tmp/mv');sys.path.insert(0,'/tmp/exact')
import chk;from chk import load,PERM,INV,M
from collections import Counter,deque
pk=[list(map(int,l.split())) for l in open('/tmp/irr/pk.txt') if l.strip()];oa=tuple(pk[0][:2]);ob=tuple(pk[0][2:4]);Kt=tuple(pk[0][4:8]);inn=[(r[0],r[1],r[2],PERM.index(tuple(r[3:7]))) for r in pk[1:]]
comp=lambda f,g:tuple(f[g[i]] for i in range(4));inv=lambda p:tuple(p.index(i) for i in range(4))
# cells named ('A',i),('B',i): keep names stable by using separate counters, web = dict (a,p)->(b,g) with a,b own numbering
def insert(s,key,xk=0):
    n=len(s)//4;s=dict(s);b0,h=s[key];H=PERM[h];X=[q for q in PERM if q[key[1]]==ob[1]][xk];Y=comp(H,comp(inv(X),Kt))
    for a,p,q,g in inn: s[n+a,p]=(n+q,g)
    s[key]=(n+ob[0],PERM.index(X));s[n+oa[0],oa[1]]=(b0,PERM.index(Y));return s
def points(s): # map corner-slot -> point; corners counted. slot name (kind,i,k)
    f={}
    def fnd(x):
        f.setdefault(x,x)
        while f[x]!=x: f[x]=f[f[x]];x=f[x]
        return x
    for (a,r),(b,g) in s.items():
        G=PERM[g];q=G[r]
        for i in range(4):
            if i!=r: f[fnd((0,a,i))]=fnd((1,b,M[q][G[i]]));f[fnd((0,a,M[r][i]))]=fnd((1,b,G[i]))
    P={x:fnd(x) for x in list(f)};t=Counter(P[x] for x in P if x[2]<4);return P,t
def cellbend(s):
    n=len(s)//4;back={(b,PERM[g][p]):(a,p) for (a,p),(b,g) in s.items()};bb={};seen=set()
    for c in range(2*n):
        for st in itertools.permutations(range(4),3):
            x=(c,)+st
            if x in seen: continue
            cyc=[]
            while x not in seen:
                seen.add(x);c0,i,pv,l=x;r=6-i-pv-l;cyc.append((0,c0) if c0<n else (1,c0-n))
                if c0<n: b,g=s[c0,r];G=PERM[g];x=(n+b,G[r],G[i],G[l])
                else: a,p=back[c0-n,r];G=INV[s[a,p][1]];x=(a,p,G[i],G[l])
            for q in cyc: bb[q]=bb.get(q,-2.)+.5/len(cyc)
    return bb
def facepts(P,s,key):
    a,r=key;return {P[0,a,i] for i in range(4) if i!=r}|{P[0,a,M[r][i]] for i in range(4) if i!=r}
def lossP(s,keyf): # change of 2-t/2 at old points, keyed by an old slot representative
    P,t=points(s);P2,t2=points(insert(s,keyf));d={}
    rep={}
    for x,v in P.items(): rep.setdefault(v,x)
    for v,x in rep.items():
        c=(2-t2[P2[x]]/2)-(2-t[v]/2)
        if c: d[x]=c
    new=set(P2.values())-{P2[x] for x in P};return d,[2-t2[v]/2 for v in new],facepts(P,s,keyf),P
random.seed(3)
if __name__=='__main__':
    for fn,m1,m2,mc in (('/tmp/exact/f3x3x3',108,324,108),('/tmp/irr/a5',250,250,120),('/tmp/irr/a8',250,250,120),('/tmp/irr/g1',80,60,60)):
        s=load(fn);keys=sorted(s);P,t=points(s);b=Counter(2-v//2 for v in t.values());ok=0;bad=0
        for k in (keys if m1>=len(keys) else random.sample(keys,m1)):
            d,new,F,Q=lossP(s,k);good=len(d)==6 and set(d.values())=={-1.0} and {Q[x] for x in d}==F and sorted(new)==[1.0]*14;ok+=good;bad+=not good
        # pairs of faces meeting at a cell
        n=len(s)//4;pairs=[]
        for a in range(n): pairs+=[((a,p),(a,q)) for p in range(4) for q in range(p)]
        inB={}
        for (a,p),(q,g) in s.items(): inB.setdefault(q,[]).append((a,p))
        for q in inB: pairs+=[(x,y) for x,y in itertools.combinations(inB[q],2)]
        samp=pairs if m2>=len(pairs) else random.sample(pairs,m2);pp=0;cc=0;ct=0
        for f,g in samp:
            a=lossP(s,f)[0];b_=lossP(s,g)[0];sf=insert(s,f);P1,_=points(sf);b2=lossP(sf,g)[0] # same old points, after f
            # compare as sets of old points seen in sf
            pp+= {P1[x] for x in b_}=={P1[x] for x in b2} and set(b2.values())=={-1.0}
        for f,g in samp[:max(20,m2//5)]:
            c0=cellbend(s);cf=cellbend(insert(s,f));cg=cellbend(insert(s,g));cfg=cellbend(insert(insert(s,f),g));K=list(c0);A=np.array([c0[x]-cf[x] for x in K]);B=np.array([c0[x]-cg[x] for x in K]);U=np.array([cf[x]-cfg[x] for x in K])-B
            W=np.array([A,B,U]);sv=np.linalg.svd(W/ np.maximum(np.linalg.norm(W,axis=1),1e-15)[:,None],compute_uv=0);ct+=1;cc+=np.linalg.norm(U)<1e-9 or sv[2]<1e-9
        aff=[]
        c0=cellbend(s)
        for k in (keys if mc>=len(keys) else random.sample(keys,mc)):
            c1=cellbend(insert(s,k));aff.append(sum(abs(c1[x]-c0[x])>1e-9 for x in c0))
        print(fn.split('/')[-1],2*n,'cells | point bends',dict(sorted(b.items(),reverse=True)),'| joinings: six old points, -1 each, 14 new +1:',ok,'of',ok+bad,'| point pairs compatible',pp,'of',len(samp),'| CELL rule: compatible',cc,'of',ct,', old cells touched min/median/max',min(aff),int(np.median(aff)),max(aff),flush=True)
