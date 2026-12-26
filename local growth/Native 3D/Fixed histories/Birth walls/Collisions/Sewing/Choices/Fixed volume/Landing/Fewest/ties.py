from distances import *
def read(label):return json.loads(sorted(base.glob('table_'+label+'_*.json'))[-1].read_text())
def paths2(w,g,a,b):
    # Independent iteration of all directed paths, including longer paths
    t=g['tt']
    f={(a,(0,0,0,0)):1};out=Counter()
    while f:
        nxt=Counter()
        for (u,d),c in f.items():
            for i in range(4):
                k=w.arrows.get((u,i))
                if k is None or t[k]>t[b]:continue
                z=d[:i]+(d[i]+1,)+d[i+1:]
                if k==b:out[z]+=c
                else:nxt[k,z]+=c
        f=nxt
    return sorted(out,key=lambda x:(sum(x),x))
def exact(mat):
    V=sp.zeros(5)
    for (a,b),c in zip(ij,mat):V[a,b]=V[b,a]=int(c)
    P=sp.Matrix(D.astype(int));G=-P*V*P.T
    return [int(G[:k,:k].det()) for k in range(1,5)]
def bad(g,u):
    t=g['T']**2;pi=g['pi']
    a=np.linalg.eigvalsh(gram((3*u+t)[pi],C))[:,0]
    b=np.linalg.eigvalsh(gram((3*u-t)[pi],C))
    return np.flatnonzero((a<1.e-8)|(b[:,0]>=-1.e-8)|(b[:,1]<=1.e-8))
def trial(name):
    r=read(name);g,w=catalog(4,list(map(tuple,r['spots'])),34)
    R,t=shortest(g,w);ids={a['index'] for a in t};orig=R[:,1]
    z=bad(g,orig);p=g['pi'];assert not r['diff']
    rec=dict(label=name,bad=len(z),ties=len(t),examples=[])
    allpaths={}
    for h in set(p[z].ravel())|ids:
        a,b=g['edges'][h]
        P=paths2(w,g,int(a),int(b))
        mn=min(map(sum,P));S={d for d in P if sum(d)==mn}
        assert {radial(d) for d in S}=={orig[h]} and (len(S)>1)==(h in ids)
        allpaths[h]=P
    print(name,'bad',len(z),'ties per failed',Counter(len(ids&set(p[k])) for k in z),'ties with more radii',sum(len({radial(d) for d in allpaths[h]})>1 for h in ids),flush=True)
    # Test two strict nonaveraging possibilities at each failed piece.
    # First relax only tied edges, then allow longer paths even on untied edges.
    for k in z:
        row=p[k];T=g['T'][row].astype(int)
        options=[sorted({radial(d) for d in allpaths[h]}) for h in row]
        mat=orig[row]*3+T*T
        trial=dict(verts=g['V'][k].tolist(),E9=mat.tolist(),minors=exact(mat),tied=[a for a,h in enumerate(row) if h in ids],options3=options,paths=[allpaths[h] for h in row])
        for label,choices in [('ties_only',[opt if h in ids else [orig[h]] for h,opt in zip(row,options)]),('all',options)]:
            arr=np.array(list(product(*choices)))
            a=np.linalg.eigvalsh(gram(arr*3+T*T,C));b=np.linalg.eigvalsh(gram(arr*3-T*T,C))
            valid=(a[:,0]>1.e-8)&(b[:,0]<-1.e-8)&(b[:,1]>1.e-8)
            trial[label]=[int(valid.sum()),len(arr)]
        rec['examples'].append(trial)
    print('local solutions',[(j,sum(bool(m[j][0]) for m in rec['examples'])) for j in ('ties_only','all')], 'first',rec['examples'][0]['minors'] if len(z) else '',flush=True)
    with (base/datetime.now().strftime('audit_'+name+'_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(rec,f)
if __name__=='__main__':
    for name in sys.argv[1:]:trial(name);gc.collect()
