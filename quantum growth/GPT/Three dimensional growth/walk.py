import numpy as np, csv, sys, time
from scipy.sparse import load_npz,diags
from scipy.special import jv
from scipy.sparse.linalg import expm_multiply

def cheb(H,t,lo,hi):
    mid=.5*(lo+hi); scale=.502*(hi-lo)
    mat=(H-mid*diags(np.ones(H.shape[0])))/scale
    order=int(scale*t[-1]+13*np.cbrt(scale*t[-1])+24)
    k=np.arange(order+1)
    P=jv(k[:,None],t[None,:]*scale)
    P[1:]*=2
    P[np.isin(k%4,[1,2])]*=-1.
    y=np.zeros((2,len(t),len(H.indptr)-1))
    temp=np.empty((2,8,len(H.indptr)-1))
    prev=np.zeros(H.shape[0]);prev[0]=1
    curr=mat@prev
    for j in range(order+1):
        if j>=2:prev,curr=curr,2*(mat@curr)-prev
        temp[j%2,j%16//2]=prev if j==0 else curr
        if j%16==15 or j==order:
            i=j//16*16
            for s in (0,1):
                coeff=P[i+s:j+1:2].T
                if len(coeff.T)==0:continue
                y[s]+=coeff@temp[s,:len(coeff.T)]
    return y
def walk(tag,N,q,T,dt,filename):
    t0=time.time()
    with np.load(tag+'.npz') as f:
        m=f['levels'][:N+1].sum(); n=f['n'][:m];M=f['M'][:m]
        X=f['X'][:m];B=X.shape[1];z=f['nb'].shape[1]
        d=f['diff'][:m]/(z*B/2); D=f['D'][:m]
    A=load_npz(tag+'_A.npz')[:m,:m].tocsr()
    H=-A+diags(q*n);del A
    degree=D
    t=np.arange(0,T+dt/2,dt)
    u=cheb(H,t,min(q*n-degree),max(q*n+degree))
    if m<40000:
        b=np.zeros(m);b[0]=1
        ref=expm_multiply(-1j*H*t[-1],b)
        assert abs((u[0,-1]+1j*u[1,-1])*np.exp(-.5j*(min(q*n-degree)+max(q*n+degree))*t[-1])-ref).max()<1e-10
    dd=np.sqrt(M.astype(float));mask=n<N
    assert abs((H@dd/dd-q*n+D)[mask]).max()<1e-9
    base=np.bincount(n,weights=d*M)/np.bincount(n,weights=M)
    dist=((X>0).sum(1)).astype(float)
    with open(filename+'.csv','x',newline='') as f,open(filename+'_bins.csv','x',newline='') as g:
        w=csv.writer(f);w.writerow('box N q t extra sd active rel_gap adjacent_gap max_stack vacuum top last2 normerr energyerr'.split())
        r=csv.writer(g);r.writerow('box N q t extra mass conditional_gap equal_gap'.split())
        means=[];tops=[]
        for j,s in enumerate(t):
            a,b=u[:,j];p=a*a+b*b
            mean=p@n;sd=np.sqrt(max(0,p@(n*n)-mean*mean))
            err=abs(a@(H@a)+b@(H@b))
            assert err<1.e-8 and abs(p.sum()-1)<1.e-9
            mass=np.bincount(n,weights=p);dmean=np.bincount(n,weights=d*p)
            w.writerow([B,N,q,s,mean,sd,p@dist,p@d*B/(B+mean),p@d,p@X.max(1),p[0],mass[-1],sum(mass[-2:]),abs(p.sum()-1),err])
            for l in range(1,len(mass)):
                if mass[l]>1.e-12:r.writerow([B,N,q,s,l,mass[l],dmean[l]/mass[l],base[l]])
            means.append(mean);tops.append(mass[-1])
        print(filename,m,'t,n',list(zip(t[::4].tolist(),np.round(means[::4],4).tolist())),'peak',max(means),'max last shell',max(tops),'seconds',time.time()-t0,flush=True)
if __name__=='__main__':
    tag=sys.argv[1]
    for N in map(int,sys.argv[2].split(',')):
        for q in map(float,sys.argv[3].split(',')):
            walk(tag,N,q,float(sys.argv[4]),float(sys.argv[5]),f'{tag}_cut{N}_{q:g}')
