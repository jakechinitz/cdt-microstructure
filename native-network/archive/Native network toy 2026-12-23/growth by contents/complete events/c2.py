src=open('/tmp/event/c1.py').read().split("for d in (")[0];exec(src)
def rim(s): bd,E,M_=ends(s);P,_=points(s);return facepts(P,s,bd[0][0])&facepts(P,s,bd[1][0])
L0_,u0,L1,m1,u1,n2,A,n1=pickle.load(open('/tmp/begin/begin.pkl','rb'));W=next(iter(n1.values()))
def study(nm,s):
    t0=time.time();bd,E,Mset=ends(s);R=rim(s);P,_=points(s);allm=[canon_(m) for m in moves(s)];L0=nloops(s);K=[bd[0][0],bd[1][0]];C=[cellsof(s,m) for m in allm];fp=[(facepts(P,s,m[:2]),facepts(P,s,m[2:4])) for m in allm]
    d=Counter()
    for m,c,f in zip(allm,C,fp): d['ends %d, neighbours %d, further %d'%(len(c&E),len(c&Mset),len(c-E-Mset)),'cuts a joining bond' if (m[:2] in K or m[2:4] in K) else '','rim points %s'%sorted((len(f[0]&R),len(f[1]&R))),nloops(swp(s,m))-L0]+=1
    print(nm,'rim points',len(R));[print('   ',k,v) for k,v in d.items()]
    P_=[{m[:2],m[2:4]} for m in allm];Z=[swp(s,m) for m in allm];subs=[()]
    for i in range(len(allm)):
        subs+=[x+(i,) for x in subs if all(not P_[i]&P_[j] for j in x)]
    pc=Counter();rng=random.Random(0);S2=[x for x in subs if len(x)==2];big=[x for x in subs if len(x)>2];
    for S in S2+rng.sample(big,min(400,len(big))):
        z=dict(s)
        for i in S:
            for k in P_[i]: z[k]=Z[i][k]
        g=legal(z);dl=nloops(z)-L0 if g else None;sg=sum(nloops(Z[i])-L0 for i in S);pc['pairs' if len(S)==2 else 'larger','legal' if g else 'ILLEGAL',(dl-sg if g and len(S)==2 else '')]+=1
    print('    compatible combinations',len(subs),dict(pc),'%.0fs'%(time.time()-t0),flush=True)
canon_=lambda m:m if m[:2]<m[2:4] else (m[2],m[3],m[0],m[1],m[5],m[4])
study('sphere 20',W);study('flat 24 + pocket',load('p2x2x3'));study('flat 54 + pocket',load('p3x3x3'))
