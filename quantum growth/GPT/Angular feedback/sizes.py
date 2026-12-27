import numpy as np,csv,time
from numba import njit
from scipy.sparse import csr_matrix,coo_matrix,block_diag
from catalogue import tables,canon
from angles import S,alpha
from binary import cheb
@njit
def additions(X,T,Z,U,n,idx,co):
    dic={canon(Z[0],U[0],n+1,idx,co):0}
    for j in range(1,len(U)):
        key=canon(Z[j],U[j],n+1,idx,co)
        assert key not in dic
        dic[key]=j
    src=np.empty(T.sum(),np.int32);dst=src.copy()
    b=np.zeros(36,np.int32);p=0
    for i in range(len(T)):
        t=T[i]
        for k in range(t):
            b[:t]=X[i,:t]
            cell=b[k]
            b[k]=b[t-1]
            for h in range(4):
                b[t-1+h]=(cell^(1<<co[cell,h]))|(1<<n)
            target=dic[canon(b,t+3,n+1,idx,co)]
            assert target>=0 and U[target]==t+3
            src[p]=i;dst[p]=target;p+=1
    hit=np.zeros(len(U),np.int64)
    for j in dst:hit[j]=1
    ndown=0
    for j in range(len(U)):
        v=np.zeros(n+1,np.int32)
        for m in range(U[j]):
            for h in range(4):v[co[Z[j,m],h]]+=1
        ndown+=(v==4).sum()
        assert hit[j]==(v.min()==4)
    return src,dst,ndown
def grow():
    cells=[];N=[];T=[];Y=[];mats=[]
    for n in range(7,11):
        with np.load(f'spheres{n}.npz') as f:
            X,u,ptr,h=[f[k] for k in ['X','T','ptr','hops']]
        A=csr_matrix((np.ones(len(h)),h,ptr),shape=(len(u),)*2)
        A.sum_duplicates();A.data[:]=1.
        cells.append(X);N.append(u*0+n);T.append(u);mats.append(A)
        Y.append(np.load(f'metrics{n}.npz')['Y'])
    A=block_diag(mats,format='csr');offset=0
    with open('links.csv','x',newline='') as f:
        q=csv.writer(f);q.writerow('from to labelled_up labelled_down distinct reachable'.split())
        for i in range(3):
            n=i+7
            l,j,down=additions(cells[i],T[i],cells[i+1],T[i+1],n,*tables(n+1))
            C=coo_matrix((np.ones(len(l)),(offset+l,offset+len(T[i])+j)),shape=A.shape).tocsr()
            C.data[:]=1.
            print(n,len(l),down,C.nnz,flush=True)
            q.writerow([n,n+1,len(l),down,C.nnz,len(np.unique(j))])
            A=A+C+C.T;offset+=len(T[i])
    assert (A.T!=A).nnz==0
    return A,np.concatenate(N),np.concatenate(T),np.vstack(Y)
def run():
    A,N,T,Y=grow()
    times=np.arange(11)/10
    with open('evolution.csv','x',newline='') as f,open('equilibrium.csv','x',newline='') as g:
        w=csv.writer(f);q=csv.writer(g)
        w.writerow('cap law t meanN sdN meanT distance busiest load neck p7 p8 p9 p10 normerr energyerr infidelity conditional8_TV conditional9_TV'.split())
        q.writerow('cap law upper_mass meanN reverse_err'.split())
        for cap in [9,10]:
            L=(N<=cap).sum();n=N[:L];u=T[:L];y=Y[:L];kin=-A[:L,:L]
            init=(n==8).astype(float);init/=np.linalg.norm(init)
            action=alpha*S(n,u)
            mean=np.bincount(n,weights=action)[n]/np.bincount(n)[n]
            for name,d in [('off',np.zeros_like(action)),('full',action),('matched',mean)]:
                U=cheb(kin,-d,init,times)
                P=abs(U)**2;norm=abs(P.sum(1)-1)
                energy=(U.conj()*(kin@U.T).T).real.sum(1)-P@d
                err=abs(energy-energy[0])
                if name=='off':ref=U
                rev=np.linalg.norm(cheb(kin,-d,U[-1],np.array([-1.]))[0]-init) if name=='full' else None
                if rev is not None:assert rev<1e-7
                assert max(norm)<1e-7 and max(err)<1e-7
                p=np.exp(d);p/=sum(p)
                q.writerow([cap,name,p[n==cap].sum(),p@n,rev])
                for i,(tm,p) in enumerate(zip(times,P)):
                    cond=[]
                    for z in [8,9]:
                        a=p[n==z];b=abs(ref[i,n==z])**2
                        cond.append(abs(a/a.sum()-b/b.sum()).sum()/2 if a.sum()>1e-10 else '')
                    row=[cap,name,tm,p@n,np.sqrt(p@((n-p@n)**2)),p@u,*(p@y[:,:3]),p@(y[:,3]>0),*np.bincount(n,weights=p,minlength=11)[7:],norm[i],err[i],1-abs(ref[i].conj()@U[i])**2,*cond]
                    w.writerow(row)
                f.flush();g.flush();print(cap,name,row[3],max(norm),max(err),flush=True)
if __name__=='__main__':run()
