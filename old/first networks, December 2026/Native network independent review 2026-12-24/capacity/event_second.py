"""Second attachment. Test the same boundary rule on all five direct children.
Also compare the newly opened seam over every saved one-join 30-cell child.
"""
from face_clock_check import getdata,B,en,up,point,web,analyse,rot
from route_symmetry import adj,switched
from size_kernel import edge_data
from collections import Counter
from itertools import combinations,product
import networkx as nx
def find(D):
    edges=[(a,b) for (a,r),(b,g) in D.items() if a<15]
    G=nx.Graph(edges)
    assert G.number_of_edges()==60
    for e,f in combinations(edges,2):
        G.remove_edges_from([e,f]);v=nx.node_connected_component(G,0);G.add_edges_from([e,f])
        if len(v) in (10,20):
            z=set(e+f);assert len(z)==4
            yield z,{D[a,r][0] for a in z for r in range(4)}-z
def data(D):
    s={(a,r):(b-15,rot.index(g)) for (a,r),(b,g) in D.items() if a<15}
    w=web(s)
    a=analyse(w)
    if a[-2:]!=(0,0) or a[2]!={4:a[0]}:return None
    V,q,f,_=point(w)
    return dict(zip(s,f)),dict(zip(s,edge_data(w)[1])),sum(a[1].values())
def ok(v,m):
    if not v:return False
    f,e,n=v
    a,b=m[:2],m[2:4];h=len(e[a]&e[b])
    return 0<h<6 and len(f[a]&f[b])==h+1
def run():
    count=Counter();tot=Counter();weights=Counter(j for k,r,j in up[en])
    for c,sw,add,back in getdata():
        s=B[c];D=adj(s);rows=list(find(D))
        assert len(rows)==len(back)
        def support(m):
            return {m[0],m[2],D[m[:2]][0],D[m[2:4]][0]}
        options=[[m for m,t,_ in sw if support(m)<=mid] for z,mid in rows]
        count.update((len(mid),len(u)) for (z,mid),u in zip(rows,options))
        if c not in weights:continue
        assert all(j==en for a,j in back)
        ms=set().union(*map(set,options))
        update={};v={}
        for m in sorted(ms):
            Y=switched(s,m)
            update[m]={k:a for k,a in Y.items() if a!=D[k]}
            v[m]=data(Y);assert ok(v[m],m)
        def check(a,b):
            if a==b:return 'same swap'
            if update[a].keys()&update[b].keys():return 'shared port'
            A=ok(v[a],b);B0=ok(v[b],a)
            if not A and not B0:return 'neither'
            Z=D|update[a]|update[b]
            if any(len({Z[i,r][0] for r in range(4)})<4 for i in range(30)):return 'duplicate'
            u=data(Z)
            n=int(A and ok(u,b))+int(B0 and ok(u,a))
            return ['neither','one order','both'][n]
        within=Counter(check(a,b) for row in options for a,b in combinations(row,2))
        across=Counter(check(a,b) for r,t in combinations(options,2) for a,b in product(r,t))
        print(c,'births',weights[c],'seams',[(sorted(z),len(mid),len(row)) for (z,mid),row in zip(rows,options)],'within',within,'across',across)
        tot.update(across)
    print('all 30 cells (adjacent cells, allowed swaps)',count)
    print('between seam pairs direct children (representatives, no symmetry weighting)',tot)
if __name__=='__main__':run()
