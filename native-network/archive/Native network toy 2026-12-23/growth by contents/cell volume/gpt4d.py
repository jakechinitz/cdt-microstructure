import numpy as np,glob,itertools
from collections import defaultdict
z=np.load([x for x in glob.glob('/mnt/user-data/uploads/**/certified_birth.npz',recursive=True)][0]);L={}
for (a,b),s in zip(z['edge_ids'],z['squared_lengths']): L[a,b]=L[b,a]=s
S=z['simplices'];N=len(S);G=np.zeros((N,5,5))
for i,j in itertools.combinations(range(5),2):
    d=np.array([L[a,b] for a,b in zip(S[:,i],S[:,j])]);G[:,i,j]=G[:,j,i]=d
g=np.zeros((N,4,4))
for i in range(4):
    for j in range(4): g[:,i,j]=.5*(G[:,0,i+1]+G[:,0,j+1]-(G[:,i+1,j+1] if i!=j else 0))
ev=np.linalg.eigvalsh(g);print('simplices',N,'smallest eigenvalue %.3g'%ev[:,0].min())
inv=np.linalg.inv(g);n=np.zeros((N,5,5));n[:,1:,1:]=inv;n[:,0,1:]=-inv.sum(1);n[:,1:,0]=-inv.sum(2);n[:,0,0]=inv.sum((1,2))
ang=defaultdict(float);fac=defaultdict(int)
for t in range(N):
    for i in range(5): fac[tuple(sorted(np.delete(S[t],i)))]+=1
for i,j in itertools.combinations(range(5),2):
    c=-n[:,i,j]/np.sqrt(n[:,i,i]*n[:,j,j]);th=np.arccos(np.clip(c,-1,1));k=[x for x in range(5) if x not in(i,j)];T=np.sort(S[:,k],1)
    for a,b in zip(map(tuple,T),th): ang[a]+=b
bd=[f for f,m in fac.items() if m==1];bt=set()
for f in bd: bt.update(itertools.combinations(f,3))
inner=[ang[h]/2/np.pi for h in ang if h not in bt];print('inner hinges',len(inner),'largest angle error in turns %.2g'%max(abs(x-1) for x in inner),'| outer hinges',len(bt),'halves off by %.2g'%max(abs(ang[h]/np.pi-1) for h in bt if abs(ang[h]/np.pi-1)<.4),'corners',sum(abs(ang[h]/np.pi-1)>=.4 for h in bt))
# boundary pieces: connected components, volume, spatial deficits
adj=defaultdict(list)
for f in bd:
    for h in itertools.combinations(f,3): adj[h].append(f)
seen=set();V0=8/(3*np.sqrt(3))
for f in bd:
    if f in seen: continue
    st=[f];seen.add(f);C=[]
    while st:
        x=st.pop();C.append(x)
        for h in itertools.combinations(x,3):
            for y in adj[h]:
                if y not in seen: seen.add(y);st.append(y)
    vol=0;da=defaultdict(float);cv=defaultdict(float)
    for x in C:
        gg=np.array([[.5*(L[x[0],x[i]]+L[x[0],x[j]]-(L[x[i],x[j]] if i!=j else 0)) for j in (1,2,3)] for i in (1,2,3)]);v=np.sqrt(np.linalg.det(gg))/6;vol+=v
        iv=np.linalg.inv(gg);m=np.zeros((4,4));m[1:,1:]=iv;m[0,1:]=-iv.sum(0);m[1:,0]=m[0,1:];m[0,0]=iv.sum()
        for i,j in itertools.combinations(range(4),2):
            k=tuple(sorted(x[q] for q in range(4) if q not in(i,j)));da[k]+=np.arccos(np.clip(-m[i,j]/np.sqrt(m[i,i]*m[j,j]),-1,1))
    print('slice with',len(C),'tetrahedra: volume in cells %.10f, largest spatial angle error in turns %.2g'%(vol/V0,max(abs(a/2/np.pi-1) for a in da.values())))
