"""Tighter triangular return bound by partition of time. Fixed times at q=-1.98."""
from bound import *
def check(tag,N,q,tvals):
    z=np.load(tag+'.npz')
    m=z['levels'][:N+1].sum(); top=z['levels'][N];B=z['X'].shape[1];n=z['n'][:m];D=z['D'][:m]
    A=load_npz(tag+'_A.npz')[:m,:m].tocsr()
    H=-A+diags(q*n)
    lo=min(q*n-D); hi=max(q*n+D)
    scale=(hi-lo)*.501;center=(hi+lo)/2
    W=(H-center*diags(np.ones(m)))/scale
    rad=scale*max(tvals)
    order=int(1.4*rad+52)
    tail=2*np.exp((order+1)*np.log(rad/2)-gammaln(order+2))/(1-rad/(2*(order+2)))
    assert tail<1e-14
    P=np.empty((order+1,top))
    prev=np.zeros(m);prev[0]=1.;curr=W@prev
    c=np.empty(order+1)
    for j in range(order+1):
        if j>=2:prev,curr=curr,2*(W@curr)-prev
        b=curr if j>0 else prev
        P[j]=b[-top:];c[j]=b[0]
    gram=P@P.T
    C2=(N+B/4)*(N+1)
    with open('pieces'+str(B)+'.csv','x',newline='') as f:
        wr=csv.writer(f);wr.writerow('B N t truncated amplitudeBound lo hi'.split())
        for t in tvals:
            L=48;K=28
            x,w=roots_legendre(K)
            s=(np.arange(L)[:,None]+(x+1)/2)*t/L
            rem=np.exp(K*np.log(scale*t/(2*L))-gammaln(K+1))
            assert rem<1.e-14
            a=np.arange(order+1)
            coeff=jv(a[None,:],s.ravel()[:,None]*scale)
            coeff[:,1:]*=2.; coeff[:,(a%4==1)|(a%4==2)]*=-1
            p=np.zeros(s.size)
            for j in range(2):
                part=coeff[:,j::2]
                p+=np.sum((part@gram[j::2,j::2])*part,axis=1)
            p=np.maximum(p,0)
            area=np.sqrt(C2*(.5*(p.reshape(L,K)@w)+1e-11))*t/L
            bound=area@np.cumsum(area)[::-1]
            b=jv(a,scale*t);b[1:]*=2.
            vac=abs(((-1j)**a*b)@c)
            row=[B,N,t,vac**2,bound,max(0,vac-bound)**2,min(1,vac+bound)**2]
            print(row,flush=True);wr.writerow(row)
if __name__=='__main__':
    check('box3_10',10,-1.98,[1.75,2.,2.25,2.375])
    check('skew18',18,-1.98,[2.375,4.875,5.,7.5])
