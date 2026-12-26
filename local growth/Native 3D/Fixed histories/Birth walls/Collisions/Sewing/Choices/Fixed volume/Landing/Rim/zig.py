from stars import *
def local(g):
    t=g['tt'];n=g['n'];p=g['pi'];E=g['edges']
    # Search for transfers through a third event in an incident simplex.
    adj=defaultdict(dict)
    for (a,b),q in zip(E.tolist(),g['unit']):
        if q>=0:
            adj[a][b]=q;adj[b][a]=q
    links=defaultdict(dict)
    for (a,k),b in g['arrows'].items():
        if t[b]==t[a]+1:
            d=tuple(int(r==k) for r in range(4))
            links[a][b]=d;links[b][a]=tuple(-u for u in d)
    return links
def add(d,e):return tuple(x+y for x,y in zip(d,e))
def shifts(g,steps=9):
    links=local(g);out={}
    source=defaultdict(dict)
    for k in np.flatnonzero(g['unit']<0):
        a,b=g['edges'][k]
        source[int(a)][int(b)]=k
    for a,z in source.items():
        f={a:{(0,0,0,0)}};seen=set(f)
        for j in range(1,steps+1):
            tmp=defaultdict(set)
            for u,d in f.items():
                for v,e in links[u].items():
                    if v not in seen:
                        for h in d:tmp[v].add(add(h,e))
            seen.update(tmp)
            for v in z.keys()&tmp.keys():
                k=z.pop(v)
                out[k]=(j,tuple(sorted(tmp[v])))
            if not z:break
            f=tmp
    return out
def inspectone(n):
    g=gather(n);t=g['tt'];z=shifts(g,9)
    s=resolve(g)[0];x=s.copy()
    print('n',n,len(z),'of',sum(g['unit']<0),'by path',Counter((j,len(d)) for j,d in z.values()).most_common(18))
    c=Counter()
    for k,(j,d) in z.items():
        R=tuple(sorted(set(map(radial,d))))
        c[(int(g['T'][k]),round(float(s[k]),4),j,R)]+=1
        x[k]=R[0]/3
    print(c.most_common(16));print(check(g,x))
    for k,(j,d) in z.items():
        if len(set(map(radial,d)))>1:
            print(g['edges'][k],t[g['edges'][k]],d,[g['pts'][v] for v in g['edges'][k]]);break
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):inspectone(n)
