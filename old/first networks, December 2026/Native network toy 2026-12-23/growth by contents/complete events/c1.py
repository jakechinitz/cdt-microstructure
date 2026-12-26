exec(open('/tmp/order/lib.py').read());import time
os.chdir('/tmp/exact')
def ends(s): # the pocket is the last 5+5 cells
    n=len(s)//4;new=lambda c:c%n>=n-5;bd=[(k,(k[0],n+v[0])) for k,v in s.items() if new(k[0])!=new(n+v[0])];assert len(bd)==2;E={x for _,e in bd for x in e};nb={}
    for (a,p),(b,g) in s.items(): nb.setdefault(a,set()).add(n+b);nb.setdefault(n+b,set()).add(a)
    return bd,E,set().union(*[nb[x] for x in E])-E
def cellsof(s,m): n=len(s)//4;return {m[0],m[2],n+s[m[:2]][0],n+s[m[2:4]][0]}
def quick(s): # local rules
    return legal(s)
for d in ('2x2x2','2x2x3','2x3x3','3x3x3'):
    t0=time.time();s=load('p'+d);n=len(s)//4;bd,E,Mset=ends(s);allm=moves(s);mv=[m for m in allm if cellsof(s,m)<=Mset];L0=nloops(s);Z=[swp(s,m) for m in mv];C=[cellsof(s,m) for m in mv];P_=[{m[:2],m[2:4]} for m in mv]
    print(d,'cells',2*n,'| event cells',len(Mset),'| swaps in all',len(allm),'inside the event',len(mv),'| single loop changes',Counter(nloops(z)-L0 for z in Z),'| rival pairs',sum(bool(P_[i]&P_[j]) for i in range(len(mv)) for j in range(i)),'| pairs sharing two cells',sum(len(C[i]&C[j])==2 and not P_[i]&P_[j] for i in range(len(mv)) for j in range(i)))
    subs=[()]
    for i in range(len(mv)): subs+=[x+(i,) for x in subs if all(not P_[i]&P_[j] for j in x)]
    tot=len(subs);subs=subs if tot<=1500 else random.Random(0).sample(subs,1500);bad=0;law=0;net=Counter()
    for S in subs:
        z=dict(s)
        for i in S:
            for k in P_[i]: z[k]=Z[i][k]
        g=legal(z);bad+=not g
        if g:
            dl=nloops(z)-L0;pr=sum(len(C[i]&C[j])==2 for x,i in enumerate(S) for j in S[:x]);law+=dl!=-4*len(S)+4*pr;net[4+dl]+=1
        if time.time()-t0>70: break
    print('    combinations',tot,'tested',len(subs),'illegal',bad,'| loop law broken',law,'| bend after the event',dict(sorted(net.items())),'%.0fs'%(time.time()-t0),flush=True)
