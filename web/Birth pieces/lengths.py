import sys,itertools,collections,numpy as np
from closed import Web
n3=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
def analyse(w,lo,hi,verbose=True):
    t=w.ticks();out=collections.defaultdict(set)
    for v,f in w.P:
        for i in range(4):
            if t[v[i+1]]-t[v[i]]==1: out[v[i]].add((v[i+1],f[i]))
    memo={}
    def disp(a,b): # set of family counts over all longest paths a->b
        if a==b: return frozenset([(0,0,0,0)])
        if t[b]<=t[a]: return frozenset()
        k=(a,b)
        if k in memo: return memo[k]
        r=set()
        for x,f in out[a]:
            for d in disp(x,b): q=list(d);q[f]+=1;r.add(tuple(q))
        memo[k]=frozenset(r); return memo[k]
    E=set()
    for v,f in w.P: E.update((v[i],v[k]) for i in range(5) for k in range(i+1,5))
    im={};re={};multi=0;none=0;kinds=collections.Counter()
    for a,b in E:
        D=disp(a,b); vec={tuple(np.round(np.array(d)@n3,9)) for d in D}
        if len(vec)>1: multi+=1
        if not vec: none+=1; continue
        s=min(sum(x*x for x in v) for v in vec); T=t[b]-t[a]
        im[a,b]=s+T*T/9; re[a,b]=s-T*T/9; kinds[T,round(s,3)]+=1
    print('  joined pairs',len(E),' more than one landing place',multi,' no unit path',none)
    print('  kinds (ticks, space^2):',dict(sorted(kinds.items())))
    def G(v,L):
        g=np.zeros((4,4))
        for i in range(4):
            for k in range(4): g[i,k]=(L[v[0],v[i+1]]+L[v[0],v[k+1]]-(0 if i==k else L[v[min(i,k)+1],v[max(i,k)+1]]))/2
        return g
    if none: return None
    A=np.array([G(v,im) for v,f in w.P]);B=np.array([G(v,re) for v,f in w.P])
    e=np.linalg.eigvalsh(A);r=np.linalg.eigvalsh(B)
    good=(e[:,0]>1e-9);sig=((r[:,0]<-1e-9)&(r[:,1]>1e-9))
    print('  pieces',len(A),' not a real shape in imaginary time',int((~good).sum()),' wrong signs in real time',int((~sig).sum()),' smallest eigenvalue %.4f'%e[:,0].min())
    if not good.all():
        c=collections.Counter()
        for q in np.nonzero(~good)[0]:
            v,f=w.P[q]; c[tuple(t[x]-t[v[0]] for x in v),round(float(e[q,0]),3)]+=1
        print('   bad ones:',c.most_common(8)); return None
    vol=np.sqrt(np.linalg.det(A))/24
    N=np.vstack([-np.ones(4),np.eye(4)]);U=N@np.linalg.inv(A)@N.T
    ang=collections.defaultdict(float);cnt=collections.Counter()
    ar={}
    for q,(v,f) in enumerate(w.P):
        for T in itertools.combinations(range(5),3):
            i,k=[x for x in range(5) if x not in T]; h=(v[T[0]],v[T[1]],v[T[2]])
            ang[h]+=np.arccos(np.clip(-U[q,i,k]/np.sqrt(U[q,i,i]*U[q,k,k]),-1,1))
            if h not in ar:
                a,b,c=im[h[0],h[1]],im[h[1],h[2]],im[h[0],h[2]]; ar[h]=np.sqrt(max(0,2*(a*b+b*c+c*a)-a*a-b*b-c*c))/4
    ins=[h for h in ang if all(lo<=t[x]<=hi for x in h)]
    S=sum(ar[h]*(2*np.pi-ang[h]) for h in ins); mx=max(abs(2*np.pi-ang[h]) for h in ins)
    nb=sum(abs(2*np.pi-ang[h])>1e-6 for h in ins)
    print('  loops bent: %d of %d, largest missing angle %.3f, sum(area x missing angle) %.3f'%(nb,len(ins),mx,S),'| ln W at 0.0459: %.3f, at 0.0768: %.3f'%(.04593*S,.0768*S),'| 4-volume %.2f, regular per event %.4f'%(vol.sum(),24*0.0427667))
    return S,vol,t
if __name__=='__main__':
    for n,T in ((4,40),(5,46)):
        print('box',n); w=Web(n,T);analyse(w,5,T-6);u0=w.ids[(0,0,0,8)]
        for j in range(4): w.birth(u0,j,'up')
        analyse(w,5,T-6)
        if len(sys.argv)>1: break
