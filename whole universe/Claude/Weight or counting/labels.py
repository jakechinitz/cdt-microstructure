# exact label sums: each cell has 4 faces, labels m=-3..3 all different on a cell, weight exp(-eta K^2), K^2 = 48-(S2... ) from the paper: K^2 = 48 - (S^2 - Sig2)/3 with S = sum m, Sig2 = sum m^2 (label sum base measure 1/7)
import itertools,math,sys
eta=0.0298668
def run(name,ncell,faces,useK):
    # faces: list of (cell a, cell b or None)
    M=range(-3,4)
    def w(ms):
        if len(set(ms))<4:return 0.
        if not useK:return 1.
        S=sum(ms);Q=sum(x*x for x in ms);return math.exp(-eta*K2(S,Q))
    inc=[[i for i,f in enumerate(faces) if c in f] for c in range(ncell)]
    last=[max(x) for x in inc];n=len(faces);tot=0.
    lab=[0]*n
    def rec(i,ww):
        nonlocal tot
        if i==n:tot+=ww;return
        for m in M:
            lab[i]=m;q=ww;ok=True
            for c in faces[i]:
                if c is None:continue
                prev=[lab[j] for j in inc[c] if j<i]
                if m in prev:ok=False;break
                if last[c]==i:q*=w([lab[j] for j in inc[c]])
            if ok:rec(i+1,q)
    rec(0,1.);Z=tot/7**n
    one=sum(w(t) for t in itertools.product(M,repeat=4))/7**4
    r=math.log(Z)-ncell*math.log(one)
    print('%-34s %-10s ln(label weight / separate cells) = %+.4f'%(name,'with K2' if useK else 'all differ',r));return r
def K2(S,Q):return KF(S,Q)
KF=lambda S,Q:48-(S*S-Q)/3 if False else (Q*0+48-(S*S-Q)/3)
M=range(-3,4)
inj=[t for t in itertools.product(M,repeat=4) if len(set(t))==4]
Z=sum(math.exp(-eta*KF(sum(t),sum(x*x for x in t))) for t in inj);av=sum(KF(sum(t),sum(x*x for x in t))*math.exp(-eta*KF(sum(t),sum(x*x for x in t))) for t in inj)/Z
print('states',2*len(inj),'mean K2 %.3f (paper 50.223)'%av)
K5=[(a,b) for a,b in itertools.combinations(range(5),2)]
P4=[(a,b) for a,b in itertools.combinations(range(4),2)]+[(c,None) for c in range(4)]
R3=[(0,1),(1,2),(0,2)]+[(c,None) for c in range(3) for _ in(0,1)]
two=[(0,1)]+[(0,None)]*3+[(1,None)]*3
for u in(False,True):
    run('two cells sharing a face',2,two,u);run('ring of 3 round an edge',3,R3,u);run('point with 4 cells',4,P4,u);run('neck: closed space of 5 cells',5,K5,u)
