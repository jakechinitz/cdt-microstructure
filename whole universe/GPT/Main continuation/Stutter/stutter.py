import sys,glob,numpy as np
from itertools import combinations
def frames(fs):
    for f in fs:
        b=open(f,'rb').read();o=0
        while o+8<=len(b):
            i,n=np.frombuffer(b,'<i4',2,o);o+=8
            if o+30*n>len(b):break
            yield int(i),np.frombuffer(b,'<i2',15*n,o).reshape(n,15).astype(np.int64);o+=30*n
def one(a,D=10):
    n=len(a);u,k=np.unique(a[:,:5],return_inverse=True);K=k.reshape(-1,5);g=np.zeros((n,5,5),int);q=5
    for i in range(5):
        for j in range(i+1,5):g[:,i,j]=a[:,q];g[:,j,i]=-a[:,q];q+=1
    key=[];c=[];s=[];tt=[]
    for o in range(5):
        I=[i for i in range(5) if i!=o];sp=np.all([g[:,p,r]==0 for p,r in combinations(I,2)],0);t=np.sort(K[:,I],1);e=t[:,0]
        for r in range(1,4):e=e*40000+t[:,r] if len(u)<40000 else 1/0
        key.append(e);c.append(np.arange(n));s.append(np.sign(g[:,I,o].sum(1))*sp);tt.append(t)
    key,c,s,tt=map(np.concatenate,(key,c,s,tt));o=np.argsort(key,kind='stable');A,B=o[::2],o[1::2];assert (key[A]==key[B]).all()
    x,y,w=c[A].tolist(),c[B].tolist(),s[B].tolist();nb=[[] for _ in range(n)]
    for p,r,z in zip(x,y,w):nb[p].append((r,z));nb[r].append((p,-z))
    h=[None]*n;h[0]=0;Q=[0]
    for p in Q:
        for r,z in nb[p]:
            if h[r] is None:h[r]=h[p]+z;Q.append(r)
    h=np.array(h)%D;V=np.bincount(h,minlength=D);cnt=np.zeros((len(u),D),int)
    for A1,z in zip(A,s[B]):
        if z:
            j=h[c[A1]] if z>0 else (h[c[A1]]-1)%D        # sheet j lies between layers j and j+1
            cnt[tt[A1],j]+=1
    deg=np.bincount(K.ravel(),minlength=len(u));home=cnt.argmax(1);m=np.zeros(D);np.maximum.at(m,home,deg);f=m/(V+np.roll(V,-1));return m,f,deg.max()/n
def act(x):
    x=np.asarray(x)-np.mean(x);n=len(x);v=x@x/n;t=1.
    for k in range(1,n//2-1,2):
        r=((x[:-k]@x[k:])+(x[:-k-1]@x[k+1:]))/n/v
        if r<0:break
        t+=2*r
    return max(t,1)
if __name__=='__main__':
    for arg in sys.argv[2:]:
        fs=sorted(glob.glob(arg+'_*.bin'));F=list(frames(fs));F=F[int(len(F)*float(sys.argv[1])):];F=F[::max(1,len(F)//250)];T=[];G=[];P=[];b=[]
        for _,a in F:
            m,f,d=one(a);p=int(m.argmax());z=lambda v:np.log((v[(p-1)%10]+v[(p+1)%10]+1e-9)/(v[(p-2)%10]+v[(p+2)%10]+1e-9))
            T.append(z(m));G.append(z(f));P.append(np.roll(m,5-p)/m.sum());b.append(d)
        e=lambda x:np.std(x)*(act(x)/len(x))**.5
        print('%-12s frames %3d | T %+.2f +- %.2f | Tf %+.2f +- %.2f | T below 0: %2.0f%% | busiest %.1f%% | busiest point by sheet, biggest centred: %s'%(arg.split('/')[-1],len(F),np.mean(T),e(T),np.mean(G),e(G),100*np.mean(np.array(T)<0),100*np.mean(b),' '.join('%2.0f'%(100*x) for x in np.mean(P,0))),flush=True)
