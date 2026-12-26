"""Finite-time evolution with the upper shell represented by its exact Gram matrix."""
from fifth_reduce import earlier,root,here
import numpy as np
from scipy.sparse import csr_matrix,diags,eye,bmat,load_npz
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply
from numpy.linalg import norm
import csv
def model(large):
    F,A=earlier()
    J=[diags(np.sqrt(A[k+1]))@m@diags(1/np.sqrt(240*A[k])) for k,m in enumerate(F)]
    Q=[np.ones(1)]
    for m in J:
        y=m@Q[-1];Q.append(y/norm(y))
    if large:
        d=diags(1/np.sqrt(240*A[-1]))
        G=d@load_npz(root/'gram.npz')@d
        outs=np.load(root/'fifth.npz')['orders']/np.sqrt(240)
    else:
        y=J.pop();G=y.T@y
        outs=np.ravel(F[-1].sum(0))/np.sqrt(240)
        Q.pop();A.pop()
    k=len(Q)
    f=np.sqrt(Q[-1]@(G@Q[-1]))
    mass=np.arange(1,k+2,dtype=float)
    ideal=mass*2
    ideal[-1]=k
    B=np.sqrt(mass[:-1]*mass[1:])
    tr=np.diag(.1*mass-ideal)+np.diag(B,1)+np.diag(B,-1)
    grid=np.linspace(0,2,81)
    target=np.array([abs(expm(-1j*t*tr)[:,0])**2 for t in grid])
    print('levels',k+1,'ideal at t=1',target[40])
    # y represents the vector Jtop*y in the final shell, hence the return block is G
    sizes=list(map(len,Q))+[len(Q[-1])]
    out=[grid,*target.T];names=['t']+['ideal'+str(int(10*m)) for m in mass]
    for mode in ('old_bulk','equal_counts','allocation','micro'):
        W=[q*(np.sqrt(i+1) if mode=='allocation' else 1.) for i,q in enumerate(Q)]
        if mode=='micro':W=[1/np.sqrt(a) for a in A]
        charges=[];means=[];std=[]
        alpha=(np.sqrt(k+1) if mode=='allocation' else 1)/f
        for i,w in enumerate(W):
            cost=np.zeros(len(w))
            if i:cost+=(J[i-1]@W[i-1])/w
            if i<k-1:cost+=(J[i].T@W[i+1])/w
            elif mode=='micro':cost+=outs
            else:cost+=alpha*(G@Q[-1])/w
            if mode=='old_bulk':cost[:]=ideal[i]
            charges.append(cost)
            mu=Q[i]**2@cost;means.append(mu);std.append(norm((cost-mu)*Q[i]))
        print(mode,'mean',np.round(means,6),'sd',np.round(std,6))
        if mode=='micro':continue
        top=ideal[-1] if mode=='old_bulk' else (np.sqrt(k) if mode=='allocation' else 1)/alpha
        charges.append(np.full(sizes[-1],top))
        h=[[None]*(k+1) for _ in range(k+1)]
        for i,c in enumerate(charges):h[i][i]=diags(-c+.1*mass[i])
        for i,j in enumerate(J):h[i+1][i]=j;h[i][i+1]=j.T
        h[k][k-1]=eye(sizes[-1]);h[k-1][k]=G
        H=bmat(h,format='csr')
        if mode!='old_bulk':
            v=np.concatenate([*W,alpha*Q[-1]])
            assert norm(H@v-.1*np.repeat(mass,sizes)*v)<1e-10
        psi=np.zeros(sum(sizes));psi[0]=1
        Y=expm_multiply(-1j*H,psi,start=0,stop=2,num=len(grid))
        levels=np.split(Y,np.cumsum(sizes)[:-1],axis=1)
        z=levels.pop()
        p=np.array([*(norm(x,axis=1)**2 for x in levels),np.sum(z.conj()*(G@z.T).T,axis=1).real]).T
        pr=np.array([*(abs(x@q)**2 for x,q in zip(levels,Q)),abs(z@(G@Q[-1])/f)**2]).T
        err=.5*np.sum(abs(p-target),axis=1)
        lost=1-pr.sum(1)
        assert np.max(abs(1-p.sum(1)))<1e-9
        print(mode,'TV peaks 1 and 2',err[:41].max(),err.max(),'shape loss',lost.max(),'p(1)',p[40])
        out.extend([*p.T,err,lost])
        names.extend([mode+str(int(m*10)) for m in mass]+[mode+'TV',mode+'leak'])
    if not large:
        # validate the compression against literal Hermitian evolution on all 4,571 webs
        for mode in ('micro','allocation'):
            w=[1/np.sqrt(x) for x in A]+[1/np.sqrt(earlier()[1][-1])] if mode=='micro' else [q*np.sqrt(i+1) for i,q in enumerate(Q)]+[np.sqrt(k+1)*(y@Q[-1])/f]
            h=[[None]*(k+1) for _ in range(k+1)]
            for i,j in enumerate(J+[y]):h[i+1][i]=j;h[i][i+1]=j.T
            operators=bmat(h,format='csr')
            v=np.concatenate(w)
            H=operators+diags(.1*np.repeat(mass,list(map(len,w)))-(operators@v)/v)
            psi=np.zeros(len(v));psi[0]=1
            Y=expm_multiply(-1j*H,psi,start=0,stop=2,num=len(grid))
            p=np.array([norm(x,axis=1)**2 for x in np.split(Y,np.cumsum(list(map(len,w)))[:-1],axis=1)]).T
            print(mode,'direct p(1)',p[40])
            if mode=='allocation':
                print('compressed vs full max',np.abs(p-np.array(out[-(k+3):-2]).T).max())
                assert np.max(np.abs(p-np.array(out[-(k+3):-2]).T))<1e-9
            else:
                out[1:1]=list(p.T);names[1:1]=['micro'+str(int(m*10)) for m in mass]
    np.savetxt(here/('fifth_trace%d.csv'%((k+1)*10)),np.array(out).T,delimiter=',',header=','.join(names),comments='')
if __name__=='__main__':
    model(False)
    if (root/'gram.npz').exists():model(True)
