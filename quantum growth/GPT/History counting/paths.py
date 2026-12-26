from collections import Counter
import csv
import networkx as nx
from itertools import combinations
def graph(k,j,side=False,both=False):
    # Background vertices fixed. No family labels used in the isomorphism test.
    # ranks 0 and h+1 are the near/far background. k=number already present.
    G=nx.DiGraph()
    for s,n in enumerate([k,k+1,k+1]):
        for i in range(n+2):
            G.add_node((s,i),anchor=(s,0) if i==0 else (s,1) if i==n+1 else None)
        G.add_edges_from([((s,i),(s,i+1)) for i in range(n+1)])
        if s==0:
            for i in range(k+2):
                G.add_edge((0,i),(1,i+int(i>=j)))
        if s==1:
            for i in range(k+3):G.add_edge((1,i),(2,i))
        if s>0 and side:
            G.add_node((s,'side'),anchor=(s,2))
            G.add_edge((s,1 if j!=1 else 2),(s,'side'))
    return G
def same(G,H,anchors):
    return nx.is_isomorphic(G,H,node_match=(lambda a,b:a['anchor']==b['anchor']) if anchors else None)
def future(G):
    return G.subgraph([v for v in G if v[0]>0])
def path_counts(G,k):
    return Counter(len(p)-1 for p in nx.all_simple_paths(G,(0,0),(1,k+2)))
if __name__=='__main__':
    with open('paths.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow(['k','slot','short','long','classes'])
        for k in range(1,33):
            group=[]
            for j in range(1,k+2):
                G=graph(k,j)
                c=path_counts(G,k)
                assert c==Counter({k+2:k+2-j,k+3:j})
                group.append((G,c))
            assert len(set(tuple(sorted(c.items())) for G,c in group))==k+1
            if k<=6:
                assert all(not same(G,H,True) and same(future(G),future(H),True) for (G,_),(H,_) in combinations(group,2))
            for j,(G,c) in enumerate(group,1):w.writerow([k,j,c[k+2],c[k+3],len(group)])
        for k in [1,2,3,4]:
            print('k',k,'isomorphic pairs even with anchors free',sum(same(graph(k,i),graph(k,j),False) for i,j in combinations(range(1,k+2),2)))
        assert not same(future(graph(1,1,True)),future(graph(1,2,True)),True)
        assert same(future(graph(1,1)),future(graph(1,2)),True)
        # Simultaneous start is obtained by changing k to zero and adding two units without continuation edges.
        G=graph(1,1)
        G.remove_node((0,1));G.add_edge((0,0),(0,2))
        H=nx.relabel_nodes(G,{(s,i):(s,3-i) for i in [1,2] for s in (1,2)})
        assert same(G,H,True)
    # Independently count paths on the unabridged port web.
    from histories import build,u,h
    for j in [1,2]:
        z=build((1,2,2),[j,0])
        H=nx.DiGraph([(i,b) for (i,f),b in z.out.items() if b is not None])
        a=z.ix[u(0),h(0)];b=z.ix[(1,1,0,0),h(0)]
        # Only monotone base directions can reach b.
        G=H.subgraph(nx.ancestors(H,b)|{b})
        c=Counter(len(p)-1 for p in nx.all_simple_paths(G,a,b))
        print('full web',j,c)
        assert c==path_counts(graph(1,j),1)
