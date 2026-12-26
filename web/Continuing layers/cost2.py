from endb import *
def bend2(w,P,cells,margin):
    F=np.array(P);tk=w.tick;D=np.array([[[0. if i==j else w.sp(p[i],p[j])+(tk[p[i]]-tk[p[j]])**2/9 for j in range(5)] for i in range(5)] for p in P]);G=(D[:,0,1:,None]+D[:,0,None,1:]-D[:,1:,1:])/2;B=np.r_[-np.ones((1,4)),np.eye(4)];U=B@np.linalg.inv(G)@B.T;an=collections.defaultdict(float);ar={}
    for i,j in itertools.combinations(range(5),2):
        r=[x for x in range(5) if x not in (i,j)];th=np.arccos(np.clip(-U[:,i,j]/np.sqrt(U[:,i,i]*U[:,j,j]),-1,1));p,q,d=D[:,r[0],r[1]],D[:,r[1],r[2]],D[:,r[0],r[2]];A=np.sqrt(np.maximum(0,2*(p*q+q*d+d*p)-p*p-q*q-d*d))/4
        for n in range(len(F)): k_=(F[n,r[0]],F[n,r[1]],F[n,r[2]]);an[k_]+=th[n];ar[k_]=A[n]
    # whole surroundings present: every wall round the triangle shared by two
    wl=collections.Counter(p[:i]+p[i+1:] for p in P for i in range(5));op=set()
    for u,c in wl.items():
        if c==1: op.update(itertools.combinations(u,3))
    g=np.linspace(-.5,.5,5);pt=np.array([(.5,c[0]+a,c[1]+b,c[2]+e_) for c in cells for a in g for b in g for e_ in g])@E;S=0;far=0;cut=0;nh=0
    for k_,a in an.items():
        if k_ in op: continue
        z=ar[k_]*(2*np.pi-a)
        if abs(z)>1e-7: S+=z;nh+=1;far=max(far,np.linalg.norm(pt-w.X[list(k_)].mean(0),axis=1).min())
    return S,far,nh
if __name__=='__main__':
    sd=int(sys.argv[1]);R=float(sys.argv[3]);rng=np.random.default_rng(sd);cells=[(0,0,0)];L=[list(cells)]
    while len(cells)<20:
        nb=sorted({tuple(np.array(c)+np.array(d)) for c in cells for d in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))}-set(cells));cells=cells+[tuple(int(q) for q in nb[rng.integers(len(nb))])];L.append(list(cells))
    for i in map(int,sys.argv[2].split(',')):
        w=Web('plain','mirror',1,cells=L[i-1],R=R);P=w.pieces();a,b=w.isok(P);S,f,nh=bend2(w,P,L[i-1],0);print('seed %d cells %d window %.1f: bad %d | cost %.3f | farthest bend from the patch %.2f links, %d bent  %.0fs'%(sd,i,R,(~a).sum()+(~b).sum(),S,f,nh,time.time()-t0),flush=True)
