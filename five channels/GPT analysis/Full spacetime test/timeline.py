"""Diagnostic following early observations of empty, nonseparating boundaries."""
from run import *
from scipy.linalg import eigvalsh
def axis(name,v,x):
    tt=v[x]
    K=int(v.max())+1
    u=tt.min(axis=1)
    i=np.where(tt.max(axis=1)-u>1,K-1,u)
    k=((tt-i[:,None])%K).sum(axis=1)
    m=np.bincount(i)
    # slice i is the entrance of slab i and the exit of slab i-1.
    nin=np.bincount(i[k==1],minlength=K)
    nout=np.bincount(i[k==4],minlength=K)
    assert (nin==np.roll(nout,1)).all()
    assert nin.min()>=5
    # Explicitly verify every minimal spatial boundary has exactly five vertices.
    for j in np.flatnonzero(nin==5):
        y=x[(i==j)&(k==1)]
        tetra=y[v[y]==j].reshape(-1,4)
        assert len(np.unique(tetra))==5 and len(np.unique(np.sort(tetra,axis=1),axis=0))==5
    # Exact compressed energy of fields constant on slabs, equal graph weights.
    A=np.eye(K)-np.roll(np.eye(K),1,axis=0)
    A=A/np.sqrt(m)[None,:]
    mu=eigvalsh(A.T@np.diag(nin/5)@A)
    assert abs(mu.min())<1.e-10
    return dict(name=name,minimum=nin.min(),five=sum(nin==5),layers=K,volume=m.sum(),
                **{'lb%d'%t:np.exp(-t*mu).sum() for t in [16,32,64,128,256,512]})
if __name__=='__main__':
    results=[]
    for i,r in saved().iterrows():
        result=axis(r.branch,*read(r.path))
        results.append(dict(id=i,step=r.step,**result))
    pd.DataFrame(results).to_csv(out/'axis.csv',mode='x',index=False)
