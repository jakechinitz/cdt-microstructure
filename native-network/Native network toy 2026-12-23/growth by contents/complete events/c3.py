src=open('/tmp/event/c2.py').read().split("def study(")[0];exec(src)
exec(open('/tmp/order/t3.py').read().split("def rk(")[1].join(['def rk(','']).split("H0=holes(W)")[0])
canon_=lambda m:m if m[:2]<m[2:4] else (m[2],m[3],m[0],m[1],m[5],m[4])
def rimset(s):
    R=rim(s);P,_=points(s);return [m for m in map(canon_,moves(s)) if len(facepts(P,s,m[:2])&R)==2 and len(facepts(P,s,m[2:4])&R)==2]
def full(nm,s,hol=True,cap=4100):
    t0=time.time();mv=rimset(s);L0=nloops(s);P_=[{m[:2],m[2:4]} for m in mv];Z=[swp(s,m) for m in mv];C=[cellsof(s,m) for m in mv];subs=[()]
    for i in range(len(mv)): subs+=[x+(i,) for x in subs if all(not P_[i]&P_[j] for j in x)]
    n_=len(subs);S_=subs if n_<=cap else random.Random(0).sample(subs,cap);h0=holes(s) if hol else None;bad=hb=law=0;net=Counter();share=Counter()
    for i in range(len(mv)):
        for j in range(i):
            if not P_[i]&P_[j]: share[len(C[i]&C[j])]+=1
    for k,S in enumerate(S_):
        z=dict(s)
        for i in S:
            for q in P_[i]: z[q]=Z[i][q]
        if not legal(z): bad+=1;continue
        dl=nloops(z)-L0;law+=dl!=-4*len(S)+4*sum(len(C[i]&C[j])==2 for x,i in enumerate(S) for j in S[:x])
        if hol and (n_<100 or k%7==0): hb+=holes(z)!=h0
        net[4+dl if 'sphere' not in nm else dl]+=1
    print(nm,'| swaps',len(mv),'rivals',sum(bool(P_[i]&P_[j]) for i in range(len(mv)) for j in range(i)),'| combinations',n_,'tested',len(S_),'| illegal',bad,'holes changed',hb,'law broken',law,'| pairs by shared cells',dict(share),'| loops above flat after event' if 'sphere' not in nm else '| loop change',dict(sorted(net.items())),'%.0fs'%(time.time()-t0),flush=True)
if __name__=='__main__':
    full('sphere 20',W)
    for d in ('2x2x2','2x2x3','2x3x3','3x3x3'): full('flat '+d,load('p'+d))
    a5=load('/tmp/irr/a5');r=random.Random(5)
    for _ in range(3): full('irregular 642',insert(a5,r.choice(sorted(a5)),r.randrange(3)),False,25)
