from bridge import counts
from itertools import combinations
from collections import Counter
from spatial import distances
import numpy as np,csv
def graph(faces,t):
    # Cut vertices are midpoints of original edges from a weight t to a weight t+1 word.
    flags=[]
    points,edges,polys=Counter(),Counter(),Counter()
    cells=0
    for I,base in faces:
        k=t-base.bit_count()
        if not 0<=k<4:continue
        cells+=1
        for j in I:
            J=[i for i in I if i!=j]
            for a in (0,1):
                if not 0<=k-a<3:continue
                v=[]
                for S in combinations(J,k-a):
                    lo=base+(a<<j)+sum(1<<q for q in S)
                    for q in J:
                        if q not in S:v.append((lo,lo+(1<<q)))
                P=tuple(sorted(v));polys[P]+=1
                le=0
                for x,y in combinations(P,2):
                    if x[0]!=y[0] and x[1]!=y[1]:continue
                    le+=1
                    for vertex in (x,y):
                        flags.append((vertex,(x,y),P,cells))
                        points[vertex]+=1;edges[(x,y)]+=1
                assert le==len(v)
    assert set(polys.values())=={2} and len(points)-len(edges)+len(polys)-cells==0
    links={};g=np.full((len(flags),4),-1,np.int32)
    for i,F in enumerate(flags):
        for r in range(4):
            key=(r,F[:r]+F[r+1:])
            if key in links:
                q=links.pop(key);g[i,r]=q;g[q,r]=i
            else:links[key]=i
    assert not links and g.min()>=0
    assert (np.diff(np.sort(g,axis=1),axis=1)>0).all()
    assert (g[g,np.arange(4)]==np.arange(len(g))[:,None]).all()
    hops=distances(g,np.arange(min(2,len(g))),True)
    return [len(flags),cells,len(points),len(edges),len(polys),max(points.values()),hops]
if __name__=='__main__':
    with open('bridge_mesh.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('m seed t flags cells points edges polygons busiest_cut_vertex hops_two_sources'.split())
        for m in [5,6,8,10,12,16,20]:
            y,facets=counts(m,31,True)
            for t in (range(m) if m<=12 else [0,1,m//4,m//2]):
                row=graph(facets,t)
                assert y[t]==row[0]
                w.writerow([m,31,t,*row])
                if t==m//2:print(m,row,flush=True)
