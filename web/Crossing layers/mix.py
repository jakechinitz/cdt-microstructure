from run import *
rng=np.random.default_rng(int(sys.argv[1]));lim=float(sys.argv[2]);R=[]
while time.time()-t0<lim:
    ps=[]
    for _ in range(rng.integers(2,5)):
        f=int(rng.integers(4));o=[x for x in range(4) if x!=f];u=[int(q) for q in rng.integers(-1,2,size=4)];c={tuple(u)}
        for _ in range(rng.integers(0,4)): v=list(sorted(c)[rng.integers(len(c))]);v[o[rng.integers(3)]]+=int(rng.choice([-1,1]));c.add(tuple(v))
        ps.append((f,sorted(c)))
    H=collections.Counter(u for f,c in ps for u in {(f,)+tuple(x) for x in c});pl=collections.Counter(u[1:] for u in {(f,)+tuple(x) for f,c in ps for x in c});mx=max(pl.values())
    try: a,b,m,i,o_,S=test(ps,show=False,R=3.1)
    except Exception as e_: print('error',repr(e_)[:80]);continue
    R.append((mx,sum(len(c) for f,c in ps),a,b,m,i,o_,S))
R=np.array(R,float);print('seed',sys.argv[1],'webs',len(R),'| most links in %d out %d | outputs not joined in %d webs'%(R[:,5].max(),R[:,6].max(),(R[:,4]>0).sum()))
for k in (1,2,3):
    q=R[R[:,0]==k]
    if len(q): print('   at most %d famil%s at one event: %d webs, clean at once %d, worst impossible %d, cost of clean ones %.2f to %.2f'%(k,'y' if k==1 else 'ies',len(q),((q[:,2]+q[:,3]+q[:,4])==0).sum(),q[:,2].max(),np.nanmin(q[:,7]),np.nanmax(q[:,7])))
