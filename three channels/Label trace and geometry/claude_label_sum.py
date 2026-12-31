import numpy as np,ctypes as C,itertools as it,time,glob,os,json
exec(open('/tmp/lab.py').read().split("def frame")[0])
lib=C.CDLL('/tmp/ti.so');P=lambda a:a.ctypes.data_as(C.c_void_p)
M=np.indices((7,)*4)-3;col=sum((M[i]==M[j]).astype(int) for i,j in it.combinations(range(4),2));K=48-(M.sum(0)**2-(M*M).sum(0))/3.
E=(.0298668*K+3*col).ravel().astype(np.float64)
gx,gw=np.polynomial.legendre.leggauss(5);gx=(gx+1)/2;gw=gw/2
def lnz(S,L,n,th,me,seed):
    N=len(S);fs=np.concatenate([np.delete(S,k,1) for k in range(4)]);cell=np.tile(np.arange(N),4);pos=np.repeat(np.arange(4),N)
    key=fs[:,0]*n*n+fs[:,1]*n+fs[:,2];u,inv,c=np.unique(key,return_inverse=True,return_counts=True);assert (c==2).all()
    o=np.argsort(inv,kind='stable');fc=cell[o].reshape(-1,2).astype(np.int32).copy();fp=pos[o].reshape(-1,2).astype(np.int32).copy()
    cf=inv.reshape(4,N).T.astype(np.int32).copy();x=np.random.default_rng(seed).integers(0,7,len(u)).astype(np.int8);r=np.zeros(L.max()+1);lay=L.astype(np.int32).copy()
    for b,w in zip(gx,gw):
        out=np.zeros(L.max()+1);lib.run(N,len(u),P(cf),P(fc),P(fp),P(lay),P(x),P(E),C.c_double(b),th,me,P(out));r-=w*out
    return r
def slices(f,i):
    z=np.load(f+'/%d.npz'%i);v=z['v'];p=z['p'][:,1:6].astype(np.int64);T=v[:,1]%40;pt=np.sort(p,1);t=T[pt];Q=[]
    for k in range(5):
        idx=[a for a in range(5) if a!=k];m=(t[:,idx]==t[:,idx[:1]]).all(1);Q.append(pt[m][:,idx])
    S=np.unique(np.concatenate(Q),axis=0);return S,T,len(v)
def ring(S,T,n,sel=None):
    Ed=np.concatenate([S[:,[a,b]] for a in range(4) for b in range(a+1,4)]);u,c=np.unique(Ed[:,0]*n+Ed[:,1],return_counts=True);w=np.zeros(40)
    for q,x in F.items():w-=x*np.bincount(T[u//n][c==q],minlength=40)
    return w
if __name__=='__main__':
    # check on GPT's spheres, many copies as layers
    J=json.load(open(H+'Sol and Fable/02 Research/Free webs 2026-12-26/Label trace and geometry/trace_results.json'))
    W=np.exp(-E);l0=np.log(W.mean())
    for nm in 'AB':
        t=np.array(J[nm]['tets']);R=2000;S=np.concatenate([t+8*k for k in range(R)]);S.sort(1);r=lnz(S,np.zeros(len(S),int),8*R,60,300,1)[0]/R
        print(nm,'direct %.4f exact %.4f'%(r-14*l0,J['soft_J'][nm]['ln_relative_to_independent']),flush=True)
    B=sorted(glob.glob(H+'ordinary3_Grown32k01/measurement/block_*'));B=[b for b in B if int(b[-8:])>=100000][:-1][::9];X=[]
    for b in B:
        for i in(0,1):
            if time.time()-t0>135:break
            S,T,n=slices(b,i);L=T[S[:,0]];r=lnz(S,L,n,60,300,7);X.append((np.bincount(L,minlength=40),ring(S,T,n),r))
    X=np.array(X);np.save('/tmp/ti.npy',X);N,w,r=[X[:,k].ravel() for k in range(3)];print('webs',len(X),'sec %.0f'%(time.time()-t0))
    m=N>150;A=np.column_stack([np.ones(m.sum()),N[m],w[m]])/np.sqrt(N[m])[:,None];y=r[m]/np.sqrt(N[m]);q,_,_,_=np.linalg.lstsq(A,y,rcond=None);res=y-A@q;cv=np.linalg.inv(A.T@A)*res.var()
    print('true ln weight = %.4f per cell (independent %.4f) + slope %.2f +- %.2f x ring term'%(q[1],l0,q[2],cv[2,2]**.5))
