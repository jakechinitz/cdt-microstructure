import itertools,networkx as nx,collections
from networkx.algorithms.isomorphism import DiGraphMatcher
L=12;OUT=16
def cell(s): return ((s+2)//3,(s+1)//3,s//3)       # the thread's cell at tick s
# place = (a,b,c) in the sheet; pile order from near to far; each unit has a start tick and runs on
def web(order,starts):
    G=nx.DiGraph();box=list(itertools.product(range(-1,7),repeat=3))
    pile={c:[] for c in box}
    for s in range(L):
        pile[cell(s)]=[u for u in order if starts[u]<=s]
    # events: base (c,'near') and far end (c,'far') of the split link, plus the extra ones between
    for c in box:
        seq=[('n',c)]+[('x',c,u) for u in pile[c]]+[('f',c)]
        for p,q in zip(seq,seq[1:]): G.add_edge(p,q,k=0)
        for g in range(3):
            d=list(c);d[g]+=1;d=tuple(d)
            if d not in pile: continue
            G.add_edge(('n',c),('n',d),k=g+1);G.add_edge(('f',c),('f',d),k=g+1)
            for u in pile[c]:                       # an extra event's side link goes to the same unit if it is there, else to nothing new
                if u in pile[d]: G.add_edge(('x',c,u),('x',d,u),k=g+1)
    for v in G: G.nodes[v]['fix']=v if v[0]!='x' else 'x'   # old events are fixed, extra ones are free to be relabelled
    return G
def same(G,H): return DiGraphMatcher(G,H,node_match=lambda a,b:a['fix']==b['fix'],edge_match=lambda a,b:a['k']==b['k']).is_isomorphic()
def after(G,t): return G.subgraph([v for v in G if sum(v[1])>=t])
st={'A':0,'B':5};N,F=web('BA',st),web('AB',st)
print('a. whole webs the same:',same(N,F));print('b. from tick 5 on the same:',same(after(N,5),after(F,5)),'| from tick 4:',same(after(N,4),after(F,4)))
s2={'A':0,'B':0};print('c. started together, same:',same(web('BA',s2),web('AB',s2)))
for k in (1,2,3,4):
    old=[chr(65+i) for i in range(k)];st={u:i for i,u in enumerate(old)};st['Z']=6;webs=[]
    for p in range(k+1): webs.append(web(old[:p]+['Z']+old[p:],st))
    cls=[]
    for w in webs:
        if not any(same(w,c) for c in cls): cls.append(w)
    fut=[]
    for w in webs:
        a=after(w,6)
        if not any(same(a,c) for c in fut): fut.append(a)
    print('d. %d units there: places %d, different webs %d, different presents %d'%(k,k+1,len(cls),len(fut)),flush=True)
