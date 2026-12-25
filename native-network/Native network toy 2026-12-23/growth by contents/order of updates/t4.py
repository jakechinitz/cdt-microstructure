src=open('/tmp/order/t3.py').read().split("H0=holes(W)")[0];exec(src)
pl=pickle.load(open('/tmp/lock/small.pkl','rb'));tor=pl[1][list(pl[4])[0]]
KC={}
def name(z):
    f=tuple(sorted((k,v) for k,v in z.items()))
    if f not in KC: KC[f]=(key(z),nloops(z))
    return KC[f]
canon=lambda m:m if m[:2]<m[2:4] else (m[2],m[3],m[0],m[1],m[5],m[4])
def nbrs(s,rule):
    if rule=='old': return [(canon(m),swp(s,m)) for m in moves(s)]
    h=holes(s);return [(m,z) for m,z in allsw(s) if (nloops(z)-nloops(s)) not in (6,-6) and holes(z)==h]
def faceq(s):
    P,t=points(s);return {k:sum(2-t[p]/2 for p in facepts(P,s,k))/6 for k in s}
def run(W,nm,rule):
    N1=nbrs(W,rule);k0=name(W)[0];rows={}
    def row(z,L,i): # clock i on web z: only swaps that cut connection i
        r=Counter()
        for m,y in L:
            if i in (m[:2],m[2:4]): r[name(z)[0]]+=1;r[name(y)[0]]-=1
        return r
    webs=[(None,W,N1)]+[(m,z,nbrs(z,rule)) for m,z in N1];R={x:{i:row(z,L,i) for i in W} for x,(m,z,L) in enumerate(webs)};q=[faceq(z) for _,z,_ in webs]
    K=sorted(W);sh=lambda i,j:(i[0]==j[0])+(W[i][0]==W[j][0]);bad=Counter();tot=Counter();big=0;badb=Counter();
    for x,i in enumerate(K):
        for j in K[x+1:]:
            c=Counter();b=Counter()
            for a,bb,sg in ((i,j,1),(j,i,-1)): # a acts first in the sum
                for u,(m,z,L) in enumerate(webs[1:],1):
                    if a in (m[:2],m[2:4]):
                        for y,v in R[0][bb].items(): c[y]+=sg*v
                        for y,v in R[u][bb].items(): c[y]-=sg*v
                        b[name(z)[0]]+=sg*(q[u][bb]-q[0][bb])
            v=max(map(abs,c.values()),default=0);tot[sh(i,j)]+=1;bad[sh(i,j)]+=v>1e-9;big=max(big,v);badb[sh(i,j)]+=max(map(abs,b.values()),default=0)>1e-9
    print('%-22s %-9s swaps %3d | pairs of clocks with leftover from swaps alone: '%(nm,rule,len(N1))+', '.join('%s %d of %d'%(('no shared cell','shared cell','two shared')[k],bad[k],tot[k]) for k in sorted(tot))+' | largest %.0f | from swap against bend: '%big+' '.join('%d'%badb[k] for k in sorted(tot))+' %.0fs'%(time.time()-t0),flush=True)
for nm,W_ in (('sphere, joined',W),('torus, fresh pocket',tor)):
    for rule in ('old','corrected'): run(W_,nm,rule)
