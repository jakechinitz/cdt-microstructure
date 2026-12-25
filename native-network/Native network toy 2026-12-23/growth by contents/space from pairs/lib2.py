exec(open('/tmp/order/lib.py').read())
exec(open('/tmp/order/t3.py').read().split("def rk(")[1].join(['def rk(','']).split("H0=holes(W)")[0])
os.chdir('/tmp/exact')
def loopid(s):
    n=len(s)//4;B={(b,PERM[g][p]):(a,p) for (a,p),(b,g) in s.items()};lid={};k=0
    for c in range(2*n):
        for t in T3:
            x=(c,)+t
            if x in lid: continue
            while x not in lid:
                lid[x]=k;cc,i,pv,l=x;r=6-i-pv-l
                if cc<n: b,g=s[cc,r];G=PERM[g];x=(n+b,G[r],G[i],G[l])
                else: a,p=B[cc-n,r];G=INV[s[a,p][1]];x=(a,p,G[i],G[l])
            k+=1
    return lid,k//2
def rimloops(s,lid,k): # six passages of the face of A cell k: the unoriented loops that run through its rim
    a,r=k;o=[i for i in range(4) if i!=r];out=[]
    for i in o:
        for j in o:
            if i!=j: l=6-i-j-r;out.append(frozenset((lid[a,i,j,l],)))
    return out
def shared(s,z,m,lid=None):
    a,p,a2,p2=m[:4]
    if lid is None: lid=loopid(s)[0]
    G=PERM[z[a,p][1]];H=INV[s[a2,p2][1]];e=0
    for i in range(4):
        for l in range(4):
            if len({i,l,p})<3: continue
            pv=6-i-l-p;i2=H[G[i]];l2=H[G[l]];pv2=6-i2-l2-p2
            x={lid[a,i,pv,l],lid[a,p,pv,l]};y={lid[a2,i2,pv2,l2],lid[a2,p2,pv2,l2]}
            e+=x==y
    return e
def comps(s):
    n=len(s)//4;f=list(range(2*n))
    def F(x):
        while f[x]!=x: f[x]=f[f[x]];x=f[x]
        return x
    for (a,p),(b,g) in s.items(): f[F(a)]=F(n+b)
    r={}
    for c in range(2*n): r.setdefault(F(c),[]).append(c)
    return list(r.values())
def closed(s): # closed three-dimensional piece by counting (all pieces together); no neighbour rule, no ten-point rule
    P,_=points(s);return len(set(P.values()))==nloops(s)-len(s)//2
