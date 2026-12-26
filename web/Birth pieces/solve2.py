import itertools,collections,sys,numpy as np,jax,jax.numpy as jnp,time
jax.config.update('jax_enable_x64',True)
from closed import Web
n3=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
n=int(sys.argv[1]);TM=int(sys.argv[2]);nb=int(sys.argv[3])
w=Web(n,TM);spots=([(0,0,0,8),(2,2,0,8)] if nb<3 else [(0,0,0,8),(1,0,0,9)])[:nb]
for c in spots:
    for j in range(4): w.birth(w.ids[c],j,'up')
ev=None
t=w.ticks();out=collections.defaultdict(set)
for v,f in w.P:
    for i in range(4):
        if t[v[i+1]]-t[v[i]]==1: out[v[i]].add((v[i+1],f[i]))
memo={}
def disp(a,b):
    if a==b: return (0,0,0,0)
    if t[b]<=t[a]: return None
    if (a,b) in memo: return memo[a,b]
    r=None
    for x,f in out[a]:
        d=disp(x,b)
        if d is not None: q=list(d);q[f]+=1;r=tuple(q);break
    memo[a,b]=r;return r
E=sorted({(v[i],v[k]) for v,f in w.P for i in range(5) for k in range(i+1,5)});ei={e:i for i,e in enumerate(E)}
sp=np.zeros(len(E));T=np.array([t[b]-t[a] for a,b in E],float);free=np.zeros(len(E),bool)
stepc=collections.defaultdict(list)
for v,f in w.P:
    for i in range(5):
        for k in range(i+1,5): stepc[v[i],v[k]].append(k-i)
for q,e in enumerate(E):
    d=disp(*e)
    if d is None: free[q]=True; m=np.mean(stepc[e]); sp[q]=m*(4-m)/3
    else: x=np.array(d)@n3; sp[q]=x@x
pi=np.array([[ei[v[i],v[k]] for i in range(5) for k in range(i+1,5)] for v,f in w.P])
act=free[pi].any(1);PA=pi[act];fi=np.nonzero(free)[0];pos=-np.ones(len(E),int);pos[fi]=np.arange(len(fi))
print('free links',len(fi),' pieces touching them',len(PA),' all pieces',len(pi))
pairs=[(i,k) for i in range(5) for k in range(i+1,5)];pq={p:q for q,p in enumerate(pairs)}
def gram(L):
    g=[]
    for i in range(1,5):
        for k in range(1,5):
            g.append((L[:,pq[0,i]]+L[:,pq[0,k]]-(0 if i==k else L[:,pq[min(i,k),max(i,k)]]))/2)
    return jnp.stack(g,-1).reshape(-1,4,4)
sp0=jnp.array(sp);TT=jnp.array(T*T/9);PJ=jnp.array(PA)
def eigs(x):
    s=sp0.at[fi].set(x); return jnp.linalg.eigvalsh(gram((s+TT)[PJ])),jnp.linalg.eigvalsh(gram((s-TT)[PJ]))
def loss(x,m):
    a,b=eigs(x); h=lambda z: jnp.sum(jnp.maximum(0,m-z)**2)
    return h(a[:,0])+h(b[:,1])+h(-b[:,0])
vg=jax.jit(jax.value_and_grad(loss));bad=jax.jit(lambda x:(lambda a,b:(jnp.sum(a[:,0]<1e-6),jnp.sum((b[:,1]<1e-6)|(b[:,0]>-1e-6)),a[:,0].min(),b[:,1].min(),b[:,0].max()))(*eigs(x)))
from scipy.optimize import minimize
x=sp[fi].copy();print('start',[float(q) for q in bad(x)])
t0=time.time()
for m in (.02,.05,.02,.08,.03):
    r=minimize(lambda z:tuple(np.asarray(q,float) for q in vg(jnp.array(z),m)),x,jac=True,method='L-BFGS-B',options=dict(maxiter=1500,maxcor=30));x=r.x
    b=[float(q) for q in bad(x)];print('margin %.2f  left %.2e  not real (imag, real time) %d %d  worst %.4f %.4f %.4f  %.0fs'%(m,r.fun,*b[:2],*b[2:],time.time()-t0),flush=True)
    if b[0]==0 and b[1]==0: best=x.copy(); found=True;break
else: found=False
if found:
    s=sp.copy();s[fi]=best;L=(s+T*T/9)[pi];A=np.array(gram(jnp.array(L)));vol=np.sqrt(np.linalg.det(A))/24
    N=np.vstack([-np.ones(4),np.eye(4)]);U=N@np.linalg.inv(A)@N.T;ang=collections.defaultdict(float);ar={}
    for q,(v,f) in enumerate(w.P):
        for a,b,c in itertools.combinations(range(5),3):
            i,k=[y for y in range(5) if y not in(a,b,c)];h=(v[a],v[b],v[c]);ang[h]+=np.arccos(np.clip(-U[q,i,k]/np.sqrt(U[q,i,i]*U[q,k,k]),-1,1))
            if h not in ar: p,o,z=L[q,pq[a,b]],L[q,pq[b,c]],L[q,pq[a,c]];ar[h]=np.sqrt(2*(p*o+o*z+z*p)-p*p-o*o-z*z)/4
    ins=[h for h in ang if all(3<=t[y]<=TM-6 for y in h)];S=sum(ar[h]*(2*np.pi-ang[h]) for h in ins)
    print('EXAMPLE FOUND. bent loops',sum(abs(2*np.pi-ang[h])>1e-6 for h in ins),'of',len(ins),' sum area x missing angle %.2f'%S,' ln W %.2f (0.0459) %.2f (0.0768)'%(.04593*S,.0768*S))
    print('4-volume of stretched pieces: smallest %.4f largest %.4f (regular 0.0428)'%(vol[act].min(),vol[act].max()))
    np.savez('example_%d_%d.npz'%(n,nb),sp=s,T=T)
    c=collections.Counter(t.values());print('events per tick',[c[k] for k in range(4,TM-4)])
    re=s-T*T/9;W=collections.defaultdict(list)
    for v,f in w.P:
        for i in range(5): W[v[:i]+v[i+1:]].append(v[i])
    fold=0;tested=0;bad=0
    F=[f for f in W if all(3<=t[y]<=TM-6 for y in f)]
    q=np.array([[re[ei[f[a],f[b]]] for a,b in ((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))] for f in F])
    g=np.zeros((len(F),3,3));g[:,0,0],g[:,1,1],g[:,2,2]=q[:,0],q[:,1],q[:,2]
    g[:,0,1]=g[:,1,0]=(q[:,0]+q[:,1]-q[:,3])/2;g[:,0,2]=g[:,2,0]=(q[:,0]+q[:,2]-q[:,4])/2;g[:,1,2]=g[:,2,1]=(q[:,1]+q[:,2]-q[:,5])/2
    e=np.linalg.eigvalsh(g)[:,0]
    # which side in real time: sign of the time-like normal along the piece = is the other corner later than the flat wall at its foot
    for f,ee in zip(F,e):
        l=W[f]
        if len(l)!=2: bad+=1;continue
        if ee<-1e-7: continue
        tested+=1
        # space-like or light-like wall: other corner must be in its future on one side and in its past on the other
        side=[]
        for x in l:
            r=[(re[ei[a,x]] if (a,x) in ei else re[ei[x,a]]) for a in f]
            side.append(1 if t[x]>max(t[a] for a in f) else -1 if t[x]<min(t[a] for a in f) else 0)
        if sorted(side)!=[-1,1]: fold+=1
    print('walls',len(F),'not shared by two',bad,'| space- or light-like walls',tested,' folded',fold)
