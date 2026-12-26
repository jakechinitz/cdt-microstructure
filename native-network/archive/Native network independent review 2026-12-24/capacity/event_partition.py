"""Can the twelve original toggles be grouped into independent reversible gates?
Check all disjoint connected partitions, all unions, both directions.
"""
from event_graph import *
import networkx as nx,json
from pathlib import Path
full=4095
def bits(x):return [i for i in range(12) if x>>i&1]
def setup():
    S,L=start();D=S[1];ms=L[1]
    res={int(x):y for x,y in json.loads(Path('event_masks_v2.json').read_text()).items()}
    good={x:v[2] for x,v in res.items() if v[0]==0}
    @lru_cache(None)
    def path(x,b):
        if b==0:return True
        return any((good[x]&good.get(x^(1<<i),0))>>i&1 and path(x^(1<<i),b^(1<<i)) for i in bits(b))
    G=nx.Graph();H=nx.Graph()
    for i,j in combinations(range(12),2):
        if support(D,ms[i].c)&support(D,ms[j].c):G.add_edge(i,j)
        if not (good[1<<i]>>j&1 and good[1<<j]>>i&1 and good[(1<<i)|(1<<j)]>>i&1 and good[(1<<i)|(1<<j)]>>j&1):H.add_edge(i,j)
    perms=[]
    for p in aut(D):
        A=[next(i for i,t in enumerate(ms) if t.after==transport(m.after,p)) for m in ms]
        perms.append([sum(1<<A[i] for i in bits(x)) for x in range(full+1)])
    print('clock conflicts',list(H.edges()),'one cycle',nx.cycle_basis(H),'shared cells graph',G.number_of_edges(),'cells covered',len(set.union(*(support(D,m.c) for m in ms))),'symmetries',len(perms))
    return G,H,good,path,perms
def test(G,good,path,perms):
    by=defaultdict(list)
    for b in range(1,full+1):
        if nx.is_connected(G.subgraph(bits(b))):by[b&-b].append(b)
    total=Counter();samples={};invariant=[];paircounts=Counter()
    def go(left,part,unions,strict):
        if not left:
            fix=all({p[x] for x in part}==set(part) for p in perms)
            sizes=tuple(sorted(x.bit_count() for x in part))
            if fix:invariant.append(([bits(x) for x in part],strict))
            for method in ['endpoint']+(['arc'] if strict else []):
                total[method,len(part),max(sizes)]+=1
                samples[method,len(part),max(sizes)]=[bits(x) for x in part]
                if sizes==(2,)*6:paircounts[method]+=1
            return
        for b in by[left&-left]:
            if left&b!=b:continue
            new=[x|b for x in unions]
            if any(y not in good for y in new):continue
            ok=strict and all(path(x,b) and path(x|b,b) and all(path(x|b,u) and path(x|b|u,u) for u in part if x&u==0) for x in unions)
            go(left^b,part+[b],unions+new,ok)
    go(full,[],[0],True)
    for method in ['endpoint','arc']:
        d={k[1:]:v for k,v in total.items() if k[0]==method}
        print(method,'count',sum(d.values()),'six pairs',paircounts[method],'number blocks, max block, count',sorted(d.items()))
        for n,b in set([min(d,key=lambda z:(-z[0],z[1])),min(d,key=lambda z:(z[1],-z[0]))]):
            print('example',n,b,samples[method,n,b])
    print('invariant',len(invariant),invariant[:12])
if __name__=='__main__':
    G,H,*data=setup()
    for graph in (H,G):test(graph,*data)
