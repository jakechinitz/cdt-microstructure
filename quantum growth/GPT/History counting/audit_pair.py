from fill import *
def measures(w,Q):
    # Euclidean Regge with boundary and independently calculated metric 4-volume
    X=w.X
    t=w.tick
    comb=itertools.combinations
    walls=collections.Counter(f for p in Q for f in comb(p,4))
    bd={f for f,n in walls.items() if n==1}
    open3={z for f in bd for z in comb(f,3)}
    edges={e for p in Q for e in comb(p,2)}
    L={e:w.sp(*e)+(float(t[e[0]]-t[e[1]]))**2/9 for e in edges}
    boundary={e:L[e] for f in bd for e in comb(f,2)}
    T=np.array(Q)
    d=np.zeros((len(Q),5,5))
    for i,j in comb(range(5),2):
        d[:,i,j]=d[:,j,i]=[L[p[i],p[j]] for p in Q]
    G=(d[:,0,1:,None]+d[:,0,None,1:]-d[:,1:,1:])/2
    B=np.r_[-np.ones((1,4)),np.eye(4)]
    U=B@np.linalg.inv(G)@B.T
    vol=np.sqrt(np.linalg.det(G)).sum()/24
    angles=collections.defaultdict(float)
    for i,j in comb(range(5),2):
        b=[q for q in range(5) if q!=i and q!=j]
        angle=np.arccos(np.clip(-U[:,i,j]/np.sqrt(U[:,i,i]*U[:,j,j]),-1.,1.))
        for p,y in zip(T[:,b].tolist(),angle):angles[tuple(p)]+=y
    interior=ext=0.
    for (i,j,k),a in angles.items():
        x,y,z=L[i,j],L[j,k],L[i,k]
        area=.5*np.sqrt(x*y-((x+y-z)/2)**2)
        if (i,j,k) in open3:ext+=area*(np.pi-a)
        else:interior+=area*(2*np.pi-a)
    # Verify link of each closed hinge is one cycle.
    rings=collections.defaultdict(list)
    for p in Q:
        for f in comb(p,3):rings[f].append(tuple(set(p)-set(f)))
    fails=0
    for f,E in rings.items():
        adj=collections.defaultdict(set)
        for i,j in E:adj[i].add(j);adj[j].add(i)
        seen=set();stack=[i]
        while stack:
            u=stack.pop()
            if u not in seen:seen.add(u);stack.extend(adj[u]-seen)
        fails+=int(len(seen)!=len(adj))
    return bd,boundary,dict(interior=interior,boundary=ext,total=interior+ext,volume=vol,disjoint_rings=fails)
def run(path):
    ns,sl,r,cut,seed=path.stem.split('_')
    w=build(tuple(map(int,ns)),tuple(map(int,sl)))
    z=json.loads(path.read_text())
    Q=[tuple(x) for x in z['Q']]
    P=[tuple(x) for x in z['P']]
    assert set(w.pieces())==set(P)
    a=verify(w,P,Q)
    bd,L,r=measures(w,Q)
    assert abs(a['cost']-r['interior'])<1e-8
    print(path.name,'cost, total, volume, rings',np.round([r['interior'],r['total'],r['volume'],r['disjoint_rings']],8),flush=True)
    return w,bd,L,dict(name=path.stem,**a,**r)
if __name__=='__main__':
    ref={}
    with open('actions.csv','x',newline='') as file:
        for path in sorted(Path().glob('1*_*.json')):
            w,bd,L,r=run(path)
            k=path.stem.split('_')[0]
            if k not in ref:ref[k]=w,bd,L
            W,A,E=ref[k]
            assert W.id==w.id
            r.update(wall_count=len(bd),delta_walls=len(bd^A),
                     delta_len=max(abs(L[i]-E[i]) for i in L if i in E),
                     tick_diffs=int((W.tick!=w.tick).sum()))
            if file.tell()==0:
                wr=csv.DictWriter(file,fieldnames=list(r));wr.writeheader()
            wr.writerow(r);file.flush()
