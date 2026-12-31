from scipy.sparse.csgraph import breadth_first_order
from verify import check
from study import *
import pandas as pd
from scipy.sparse.csgraph import maximum_flow

def flow(t,z,p):
    # Rows of p contain near-end IDs below cutoff and all far IDs shifted up.
    n=len(p)
    terminal={tuple(f):int(v) for f,v in zip(t,z)}
    bound=t.max()+1
    assert all(f<bound for f in t.ravel())
    near=p<bound
    k=near.sum(1)
    assert (k>0).all() and (k<5).all()
    p=np.sort(p,axis=1)
    faces=np.stack([np.delete(p,i,axis=1) for i in range(5)],axis=1).reshape(-1,4)
    f,inverse,num=np.unique(faces,axis=0,return_inverse=True,return_counts=True)
    assert np.array_equal((f[:,0]>=bound)|(f[:,-1]<bound),num==1)
    assert num.max()==2
    inner=np.flatnonzero(num[inverse.ravel()]==2)
    pairs=inner[np.argsort(inverse.ravel()[inner])].reshape(-1,2)//5
    ids=np.flatnonzero(k==4)
    assert len(ids)==len(t) and set(map(tuple,p[ids,:4]))==set(terminal)
    side=np.array([terminal[tuple(p[i,:4])] for i in ids],int)
    periph=np.column_stack([ids,n+side])
    a,b=np.concatenate([pairs,periph]).T
    capacity=sp.csr_matrix((np.ones(len(a),np.int32),(a,b)),shape=(n+2,n+2))
    capacity=(capacity+capacity.T).tocsr()
    assert capacity.max()==1 and connected_components(capacity,directed=False)[0]==1
    result=maximum_flow(capacity,n,n+1)
    resid=capacity-result.flow
    resid.eliminate_zeros()
    marked=np.zeros(n+2,bool)
    marked[breadth_first_order(resid,n,directed=True,return_predecessors=False)]=True
    assert not marked[-1] and (marked[a]!=marked[b]).sum()==result.flow_value
    return int(result.flow_value)

def read(path):
    if path.endswith('.npz'):
        with np.load(path) as z:return z['v'][:,1],z['p'][:,1:6]
    d=json.load(open(path));lab={int(k):v for k,v in d['vtime'].items()}
    ids=np.array(sorted(lab))
    return np.array([lab[k] for k in ids]),np.searchsorted(ids,np.array(list(d['pent'].values()),np.int64))

def run(row):
    v,x=read(row.path)
    end=row.layer;time=v[x];mask=time==end;cnt=mask.sum(1)
    # Sort the spatial tetrahedra just as in the main analysis.
    t,m=np.unique(np.sort(x[cnt==4][mask[cnt==4]].reshape(-1,4)),axis=0,return_counts=True)
    assert len(t)==row.n and (m==2).all()
    nb,_,G,_=src.structure(t)
    z=check(t,G,nb,row)
    offset=int(t.max()+1)
    p=np.vstack([np.hstack((t[:,:k],t[:,k-1:]+offset)) for k in range(1,5)])
    null=flow(t,z,p)
    assert 0<null<=12
    outrow=dict(branch=row.branch,step=row.step,layer=end,n=len(t),smaller=row.maxpart,product=null)
    for delta,key in [(-1,'past'),(1,'future')]:
        far=(end+delta)%(v.max()+1)
        ids=(cnt>0)&((time==far).sum(1)+cnt==5)
        p=x[ids]+(~mask[ids])*offset
        outrow[key]=flow(t,z,p)
        outrow[key+'_pieces']=len(p)
    return outrow
if __name__=='__main__':
    df=pd.read_csv('sample.csv').query('rank==0 and target==1').groupby('branch').nth([0,4,9])
    assert len(df)==30
    results=[run(row) for row in df.itertuples(index=False)]
    src.write(out/'slabs.csv',results)
    print(pd.DataFrame(results)[['branch','n','smaller','product','past','future']].to_string(index=False))
