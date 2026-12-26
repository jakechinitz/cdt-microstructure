from sheet import *
def grow(seed,useanti,maxN=1200,tlimit=25,pick='big'):
    rng=random.Random(seed);bits=[list(b) for b in itertools.product((0,1),repeat=4)]
    t0=time.time();hist=[]
    while True:
        B=np.array(bits,np.int8);N,m=B.shape;I={r.tobytes():i for i,r in enumerate(B)}
        nb=[]
        for i in range(N):
            q=[]
            for j in range(m):
                r=B[i].copy();r[j]^=1;k=I.get(r.tobytes())
                if k is not None:q.append(k)
            nb.append(q)
        assert all(len(q)==4 for q in nb)
        anti=[I.get((1-B[i]).astype(np.int8).tobytes()) for i in range(N)] if useanti else None
        hist.append((m,N))
        if N>=maxN:return hist,'reached',B
        if time.time()-t0>tlimit:return hist,'time',B
        S=Cadical153(bootstrap_with=clauses(nb,anti));sols=[];tried=0
        starts=list(range(N));rng.shuffle(starts)
        for s in starts[:12]:
            S2=Glucose4(bootstrap_with=clauses(nb,anti)+[[3*s+1]]);S2.set_phases([rng.choice((1,-1))*(v+1) for v in range(3*N)])
            for _ in range(25):
                if not S2.solve():break
                l=lab(S2.get_model(),N);tried+=1
                S2.add_clause([-(3*v+(1 if l[v]==0 else 2 if l[v]==1 else 3)) for v in range(N)])
                up=np.where(l>=0)[0];dn=np.where(l<=0)[0]
                nb2,new=expand(nb,l);B2=np.zeros((len(nb2),m+1),np.int8);B2[:N,:m]=B;B2[:N,m]=(l==1)
                for v,k in new.items():B2[k,:m]=B[v];B2[k,m]=1
                D=dist(nb2);H=(B2[:,None,:]!=B2[None,:,:]).sum(2) if len(B2)<1500 else None
                if H is not None and (D!=H).any():continue
                sols.append((len(new),B2))
                if time.time()-t0>tlimit:break
            S2.delete()
            if len(sols)>=60 or time.time()-t0>tlimit:break
        S.delete()
        if not sols:return hist,('stuck: %d sheets keep four links, none keeps steps = bits'%tried if tried else 'stuck: no sheet at all'),B
        if pick=='big':
            M=max(s[0] for s in sols);sols=[s for s in sols if s[0]==M]
        bits=rng.choice(sols)[1].tolist()
if __name__=='__main__':
    for ua in(True,False):
        for pick in('big','any'):
            for seed in range(2):
                h,why,B=grow(seed,ua,pick=pick,tlimit=22);a=np.array(h,float);k=len(a)//2
                p=np.polyfit(np.log(a[k:,0]),np.log(a[k:,1]),1)[0] if len(a)>4 else 0
                print('opposites' if ua else 'no opposites',pick,seed,'|',why,'| p %.2f |'%p,' '.join('%d:%d'%x for x in h[::max(1,len(h)//12)]),'last %d:%d'%h[-1],flush=True)
