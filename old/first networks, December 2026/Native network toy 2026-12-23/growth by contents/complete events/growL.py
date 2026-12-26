src=open('/tmp/event/c3.py').read().split("if __name__")[0];exec(src)
import sys as _s
rule,seed,target,tmax=ARGS;rng=random.Random(seed);t0=time.time()
fn='/tmp/event/tmp_%s_%d'%(rule,seed)
import strain,subprocess
def movesf(s): strain.write(s,fn);return [canon_(tuple(map(int,l.split()))) for l in subprocess.run(['/tmp/exact/lm',fn],capture_output=True,text=True).stdout.split('\n') if l]
def through(s,ks):
    n=len(s)//4;back=None;loops_=set();cnt=0;seen=set()
    B=BK(s)
    for (a,r) in ks:
        for pv in range(4):
            for l in range(4):
                for i in [6-r-pv-l] if len({r,pv,l})==3 else []:
                    x=(a,i,pv,l)
                    if x in seen: continue
                    cnt+=1
                    while x not in seen:
                        seen.add(x);cc,ii,vv,ll=x;q=6-ii-vv-ll
                        if cc<n: b,g=s[cc,q];G=PERM[g];x=(n+b,G[q],G[ii],G[ll])
                        else: aa,p=B[cc-n,q];G=INV[s[aa,p][1]];x=(aa,p,G[ii],G[ll])
        b,g=s[a,r];q=PERM[g][r]
        for pv in range(4):
            for l in range(4):
                if len({q,pv,l})==3:
                    x=(n+b,6-q-pv-l,pv,l)
                    if x in seen: continue
                    cnt+=1
                    while x not in seen:
                        seen.add(x);cc,ii,vv,ll=x;qq=6-ii-vv-ll
                        if cc<n: b2,g2=s[cc,qq];G=PERM[g2];x=(n+b2,G[qq],G[ii],G[ll])
                        else: aa,p=B[cc-n,qq];G=INV[s[aa,p][1]];x=(aa,p,G[ii],G[ll])
    return cnt/2
def BK(s): return {(b,PERM[g][p]):(a,p) for (a,p),(b,g) in s.items()}
def dloops(s,z,ks): return round(through(z,ks)-through(s,ks))
def measure(s):
    n=len(s)//4;adj=[[] for _ in range(2*n)]
    for (a,p),(b,g) in s.items(): adj[a].append(n+b);adj[n+b].append(a)
    tot=0;S=rng.sample(range(2*n),min(60,2*n))
    for o in S:
        d={o:0};Q=deque([o])
        while Q:
            x=Q.popleft()
            for y in adj[x]:
                if y not in d: d[y]=d[x]+1;Q.append(y)
        tot+=sum(d.values())
    P,t=points(s);return tot/len(S)/(2*n),max(Counter(P.values()).values())/(20*n),nloops(s)-4*n,Counter(t[p] for p in set(P.values()))
s=load('/tmp/exact/f4x4x4');marks_=[512,1000,2000];refused=0;ev=0;out=[]
while len(s)//2<target and time.time()-t0<tmax:
    k=rng.choice(sorted(s));u=insert(s,k,rng.randrange(3))
    if rule!='none':
        mv=movesf(u);R=rim(u);P,_=points(u);near=[(m,len(facepts(P,u,m[:2])&R),len(facepts(P,u,m[2:4])&R)) for m in mv]
        if rule=='any':
            c=[m for m,x,y in near if x>=2 and y>=2]
            if c: u=swp(u,rng.choice(c))
        else:
            c=[m for m,x,y in near if x==2 and y==2];Z={m:swp(u,m) for m in c};D={m:dloops(u,Z[m],[m[:2],m[2:4]]) for m in c};opt=[Z[m] for m in c if D[m]==-4]
            for x,m in enumerate(c):
                for m2 in c[:x]:
                    if {m[:2],m[2:4]}&{m2[:2],m2[2:4]} or len(cellsof(u,m)&cellsof(u,m2))!=2: continue
                    z=dict(Z[m]);z[m2[:2]]=Z[m2][m2[:2]];z[m2[2:4]]=Z[m2][m2[2:4]]
                    if dloops(u,z,[m[:2],m[2:4],m2[:2],m2[2:4]])==-4 and legal(z): opt.append(z)
            if not opt: refused+=1;continue
            u=rng.choice(opt)
    s=u;ev+=1
    if marks_ and len(s)//2>=marks_[0]: marks_.pop(0);md,big,b,tc=measure(s);out.append((len(s)//2,md));print('%-8s seed %d cells %4d bend %+d | mean distance %.2f | biggest point %.2f%% | points by corners %s | joinings refused %d | %.0fs'%(rule,seed,len(s)//2,b,md,100*big,dict(sorted(tc.items())),refused,time.time()-t0),flush=True)
pickle.dump(s,open(fn+'.pkl','wb'))
if len(out)>1: print('%-8s seed %d dimension over the last factor %.1f: %.2f | legal at the end %s'%(rule,seed,out[-1][0]/out[0][0],np.log(out[-1][0]/out[0][0])/np.log(out[-1][1]/out[0][1]),legal(s)))
