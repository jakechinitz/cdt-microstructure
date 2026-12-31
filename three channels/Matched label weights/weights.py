from graphs import *
sys.path.insert(0,str(here.parent/'Label trace and geometry'))
import trace_check as tc
os.chdir(here)
pats=patterns()
cases={'soft':(3,.0298668),'hard':(None,tc.eta),'only':(None,0.)}
def contains():
    idx={}
    for i,g in enumerate(pats):idx.setdefault(tuple(sorted(dict(g.degree()).values())),[]).append(i)
    allsub=[]
    for i,g in enumerate(pats):
        sub=[]
        for k in range(3,g.size()):
            for edges in it.combinations(g.edges,k):
                q=nx.Graph();q.add_edges_from(edges)
                if min(dict(q.degree()).values())<2:continue
                parts=[]
                for comp in nx.connected_components(q):
                    h=q.subgraph(comp)
                    ids=idx[tuple(sorted(dict(h.degree()).values()))]
                    parts.append(next(j for j in ids if nx.is_isomorphic(pats[j],h)))
                sub.append(parts)
        allsub.append(sub)
    return allsub
def tensors(W):
    h=np.ones(7)/7**.5
    for i in range(130):
        x=np.einsum('abcd,b,c,d->a',W,h,h,h); x/=np.linalg.norm(x)
        if np.linalg.norm(h-x)<2.e-15:break
        h=x
    U=np.linalg.qr(h[:,None],mode='complete')[0];U[:,0]=h
    G=np.einsum('ijkl,ia,jb,kc,ld->abcd',W,U,U,U,U,optimize=True)
    c=G[0,0,0,0]
    assert np.max(abs(G[1:,0,0,0]))<2.e-13*c
    return {i:G[(slice(1,None),)*i+(0,)*(4-i)]/c for i in range(2,5)},np.log(c/49)
def compute(W,subs):
    T,bulk=tensors(W)
    raw=[];w=[]
    for i,g in enumerate(pats):
        idx={frozenset(e):j for j,e in enumerate(g.edges)}
        args=[]
        for v in g:
            args.extend([T[g.degree(v)],[idx[frozenset(e)] for e in g.edges(v)]])
        value=float(np.einsum(*args,optimize='greedy'))
        raw.append(value)
        corr=sum(math.prod(raw[j] for j in q) for q in subs[i])
        w.append(math.log1p(value+corr)-sum(w[q[0]] for q in subs[i] if len(q)==1))
    return dict(bulk=bulk,w=w,raw=raw)
def evaluate():
    subs=contains()
    order=[g.size() for g in pats]
    ans=dict(order=order,tags=[nx.to_graph6_bytes(g,header=False).decode().strip() for g in pats])
    for name,params in cases.items():
        z=compute(tc.tensor(1,*params),subs)
        ans[name]=z
        print(name,z['bulk'],[round(v,8) for v in z['w'][:10]],flush=True)
    return ans
if __name__=='__main__':
    ans=evaluate()
    with open('coeffs.json','x') as out:json.dump(ans,out,indent=2)
