"""Use the saved hopping incidence (or exact pair recurrence), with its full return diagonal."""
from pathlib import Path
import numpy as np, csv,sys
from scipy.sparse import diags,load_npz
from scipy.sparse.linalg import eigsh
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Three dimensional growth'))
from seed import build
def graph(tag,N):
    if tag=='pair':
        n,x,y,A=build(N)
        return A,n,2,1,abs(x-y)
    base=Path(__file__).resolve().parents[1]/'Three dimensional growth'
    d=np.load(base/(tag+'.npz'))
    m=d['levels'][:N+1].sum()
    A=load_npz(base/(tag+'_A.npz'))[:m,:m].tocsr()
    return A,d['n'][:m],d['X'].shape[1],d['nb'].shape[1],d['diff'][:m]
def extremal(tag,N,rule):
    A,n,B,z,diff=graph(tag,N)
    h=1/(1+z/2)
    V=B+n
    T=h*B+2*n
    R=diags(T)-A
    D=np.sqrt(T) if rule=='per_port' else np.ones(len(n))
    W=diags(1/D)
    M=W@R@W
    # eigensolver works in the parity-transformed basis, with no restriction on vector signs
    kwargs=dict(sigma=0.,which='LM') if tag=='pair' else dict(which='SA')
    eig,U=eigsh(M,k=1,tol=1e-11,v0=np.ones(len(n)),**kwargs)
    g=U[:,0]
    err=np.linalg.norm(M@g-eig[0]*g)
    f=g/D;f/=np.linalg.norm(f);f*=np.sign(f[0])
    assert err<1e-8 and f.min()>-1e-9
    p=f*f;mean=p@V
    hop=f@(A@f)
    loss=p@T-hop
    if rule=='per_port':assert abs(loss/(p@T)-eig[0])<1e-8
    else:assert abs(loss-eig[0])<1e-8
    defect=2-hop/mean
    ret=[tag,N,rule,len(n),eig[0],mean,mean-B,np.sqrt(p@((V-mean)**2))/mean,p[n==N].sum(),p[n==0].sum(),2*p@diff/(z*mean),loss,loss/(p@T),defect,.02-defect,err]
    print(tag,N,rule,'V',round(mean,4),'min',round(eig[0],6),'L/V',round(defect,6),flush=True)
    return ret,f
if __name__=='__main__':
    with open('roots.csv','x',newline='') as out:
        writer=csv.writer(out)
        writer.writerow('graph cap law dim min V added cv atcap bare rough cost perport lossRatio energyPerV residual'.split())
        for tag,limits in [('pair',[8,16,32,64,128,256,448]),('skew18',[6,10,14,18]),('box3_10',[6,8,10])]:
            for N in limits:
                for law in ['total','per_port']:
                    row,f=extremal(tag,N,law)
                    writer.writerow(row);out.flush()
                    if tag=='pair':
                        with open(f'{law}{N}.npy','xb') as file: np.save(file,f)
