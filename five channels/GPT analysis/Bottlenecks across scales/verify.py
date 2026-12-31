from study import *
import pandas as pd
from scipy.sparse.linalg import expm_multiply
from scipy.sparse.csgraph import breadth_first_order

def check(t,G,nb,row):
    n=len(t)
    cells=set(map(tuple,t.tolist()))
    # Each link of a vertex has triangles. A missing triangular face
    # in that link is a candidate if the opposite face exists in the slice.
    faces={};link=defaultdict(lambda:defaultdict(set))
    for i,(a,b,c,d) in enumerate(t.tolist()):
        for f in ((a,b,c),(a,b,d),(a,c,d),(b,c,d)):
            if f not in faces:
                x,y,z=f
                link[x][y].add(z);link[x][z].add(y)
                faces[f]=[i]
            else:faces[f].append(i)
    # One spanning tree. Each tree edge in the cut toggles its entire subtree.
    order,par=breadth_first_order(G,0)
    bits=[1<<i for i in range(n)]
    for j in order[:0:-1]:bits[par[j]]|=bits[j]
    assert bits[0].bit_count()==n
    best=0;candidate=None;count=0
    for a,A in link.items():
        for b,B in A.items():
            for c,d in combinations(sorted(x for x in B if x>b),2):
                if d not in A[c] or (b,c,d) not in faces or (a,b,c,d) in cells:continue
                count+=1
                side=0
                for f in combinations((a,b,c,d),3):
                    u,v=faces[f]
                    if par[u]==v:side^=bits[u]
                    if par[v]==u:side^=bits[v]
                r=side.bit_count()
                if min(r,n-r)>best:best=min(r,n-r);candidate=(a,b,c,d)
    assert count==int(row.missing) and row.neck_count==count and best==int(row.maxpart)
    if not best:return None
    M=G.tolil()
    for f in combinations(candidate,3):
        a,b=faces[f];M[a,b]=M[b,a]=0
    nc,z=connected_components(M.tocsr(),directed=False)
    assert nc==2 and np.bincount(z).min()==best
    assert (z[:,None]!=z[nb]).sum()==8
    return z

if __name__=='__main__':
    tag=sys.argv[1]
    ref=pd.read_csv(out/(tag+'.csv')).query('target==1').set_index('id')
    records=[]
    for i,(name,step,rank,layer,path,t) in enumerate(controls() if tag=='controls' else sample()):
        row=ref.loc[i]
        assert name==row.branch and step==row.step and layer==row.layer
        t=np.unique(np.sort(t,axis=1),axis=0)
        n=len(t)
        nb,_,G,_=src.structure(t)
        z=check(t,G,nb,row)
        rng=np.random.default_rng(28710+i)
        data=dict(branch=name,id=i,step=step,rank=rank,layer=layer,n=n,largest=row.largest)
        for target in [4,16,64]:
            m=max(12,round(n/target));errors=[]
            for rep in range(3):
                lab=voronoi(nb,rng.choice(n,m,replace=False))
                mass=np.bincount(lab).astype(float)
                if z is not None:
                    pos=np.bincount(lab,weights=z)
                    errors.append(np.minimum(pos,mass-pos).sum()/n)
                if target==64 and rep==0:
                    P=sp.csr_matrix((np.ones(n),(np.arange(n),lab)),shape=(n,m))
                    gap,v=mode(P.T@G@P,mass,rng)
                    y=v[lab]
                    assert abs(y.sum())<1.e-5 and abs(y@y-1)<1e-7
                    ht=n**(2/3)
                    autocorr=y@expm_multiply((G*.25-sp.eye(n))*ht,y)
                    assert np.exp(-gap*ht)-1.e-8<=autocorr<=np.exp(-row.scaled)+1.e-8
                    data.update(ac=autocorr,fast_block_ac=np.exp(-gap*ht),max_ac=np.exp(-row.scaled))
            data['err'+str(target)]=np.mean(errors) if errors else float('nan')
        records.append(data)
        if tag=='controls' or i%50==49:print(i,name,data['err64'],data['ac'],flush=True)
    src.write(out/('audit_'+tag+'.csv'),records)
