from validate import *
def cut(K,x,y):
    # Tetrahedra of the parent vertex link with their child of origin
    tet={};seam=set()
    for k in K:
        s=set(k)&{x,y}
        if len(s)==2:seam.add(keyz(set(k)-s))
        if len(s)==1:tet[keyz(set(k)-s)]=next(iter(s))
    faces=defaultdict(list)
    for i,t in enumerate(tet):
        for f in C(t,3):faces[f].append(i)
    tags=list(tet.values());blocks=np.array(tags)==x
    cutfaces=set();A=np.zeros((len(tet),len(tet)))
    for f,(i,j) in faces.items():
        A[i,j]=A[j,i]=1
        if tags[i]!=tags[j]:cutfaces.add(f)
    assert cutfaces==seam
    # Undo the contraction by splitting this link and adding the seam cones
    restored={keyz((*t,u)) for t,u in tet.items()}|{keyz((*f,x,y)) for f in cutfaces}
    assert restored=={k for k in K if x in k or y in k}
    def tree(a):
        reached={0}
        while True:
            nxt=reached|set(np.flatnonzero(a[list(reached)].sum(axis=0)))
            if nxt==reached:break
            reached=nxt
        assert len(reached)==len(a)
        s,ld=np.linalg.slogdet((np.diag(a.sum(axis=1))-a)[1:,1:])
        assert s>0
        return ld
    logp=tree(A[blocks][:,blocks])+tree(A[~blocks][:,~blocks])-tree(A)+math.log(len(seam)/(len(A)-1))
    return len(A),min(sum(blocks),sum(~blocks)),math.exp(logp)
if __name__=='__main__':
    data=list(csv.DictReader(open('parents.csv')))
    for n in names:
        K=verify(n+'_audit_0')[0]
        for r in data:
            if r['start']==n:r['size'],r['small'],r['prob']=cut(K,int(r['x']),int(r['y']))
    print('count and min/median/max',len(data),np.percentile([r['prob'] for r in data],[0,50,100]))
    with open('cuts.csv','x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
