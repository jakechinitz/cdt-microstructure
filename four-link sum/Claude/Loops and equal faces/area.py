import numpy as np,itertools,collections
rng=np.random.default_rng(1)
E=list(itertools.combinations(range(5),2));ei={e:i for i,e in enumerate(E)}
T=[tuple(ei[p] for p in itertools.combinations(t,2)) for t in itertools.combinations(range(5),3)]
T=np.array(T)
def F(s):
    a,b,c=s[T[:,0]],s[T[:,1]],s[T[:,2]]
    return 2*(a*b+b*c+c*a)-a*a-b*b-c*c-3
def J(s):
    M=np.zeros((10,10))
    for r,(i,j,k) in enumerate(T):
        a,b,c=s[i],s[j],s[k];M[r,i]=2*(b+c-a);M[r,j]=2*(a+c-b);M[r,k]=2*(a+b-c)
    return M
def gram(s):
    G=np.zeros((4,4))
    for i in range(1,5):
        for j in range(1,5):
            sij=0 if i==j else s[ei[min(i,j),max(i,j)]]
            G[i-1,j-1]=(s[ei[0,i]]+s[ei[0,j]]-sij)/2
    return G
found={}
hits=0
for t in range(60000):
    s=rng.normal(size=10)*rng.choice([1,2,4])+rng.choice([0,1])
    ok=False
    for it in range(60):
        f=F(s)
        if np.abs(f).max()<1e-11: ok=True;break
        try:d=np.linalg.solve(J(s),f)
        except Exception:break
        n=np.abs(d).max();s=s-d*min(1,3/n)
        if np.abs(s).max()>1e4:break
    if not ok:continue
    hits+=1
    # canonical under vertex relabelling: sorted lengths + sorted vertex sums
    key=(tuple(np.round(np.sort(s),4)),)
    if key not in found:
        w=np.linalg.eigvalsh(gram(s));cond=np.linalg.cond(J(s))
        tets=[]
        for v in range(5):
            o=[u for u in range(5) if u!=v];G=np.array([[ (s[ei[min(o[0],i),max(o[0],i)]]+s[ei[min(o[0],j),max(o[0],j)]]-(0 if i==j else s[ei[min(i,j),max(i,j)]]))/2 for j in o[1:]] for i in o[1:]])
            e=np.linalg.eigvalsh(G);tets.append((int((e>1e-9).sum()),int((e<-1e-9).sum())))
        found[key]=[0,(int((w>1e-7).sum()),int((w<-1e-7).sum())),tets,cond]
    found[key][0]+=1
print('converged',hits,'different shapes',len(found))
for k,v in sorted(found.items(),key=lambda z:-z[1][0])[:40]:print(v[0],'signature(+,-)',v[1],'cells',v[2],'cond %.0f'%v[3],k[0])
