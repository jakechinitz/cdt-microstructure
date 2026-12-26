import sys,numpy as np,scipy.sparse as sp
from scipy.sparse.linalg import eigsh
def load(fn):
    R={}
    for l in open(fn):
        if not l.endswith('\n'): continue
        w=l.split();i=int(w[0]);R[i]=(int(w[1]),int(w[2]),int(w[3]),int(w[4]),{int(x.split(':')[0]):int(x.split(':')[1]) for x in w[5:]})
    return R
def ham(R):
    K=len(R);X=np.array([R[i][0] for i in range(K)],float);hub=np.array([R[i][2] for i in range(K)]);deg=np.zeros(K);din=np.zeros(K);r=[];c=[];v=[];bad=0
    for i in range(K):
        for j,m in R[i][4].items():
            deg[i]+=m if j!=i else 0
            if j<K and j!=i:
                b=R[j][4].get(i,0)
                if m*R[j][1]*1!=b*R[i][1] : bad+=1
                r.append(i);c.append(j);v.append(np.sqrt(m*b));din[i]+=m
    A=sp.csr_matrix((v,(r,c)),shape=(K,K));return K,X,hub,deg,din,A,bad
def low(R,t,outer=True):
    K,X,hub,deg,din,A,bad=ham(R);D=deg if outer else din
    H=sp.diags(t*D-.26893*X)-t*A
    if K<600: w,v=np.linalg.eigh(H.toarray());e=w[0];p=v[:,0]**2
    else: w,v=eigsh(H,k=1,which='SA');e=w[0];p=v[:,0]**2
    return e,(p*X).sum(),p[0],(p*D).sum(),(p*hub).sum()
if __name__=='__main__':
    for fn in sys.argv[1:]:
        R=load(fn);K,X,hub,deg,din,A,bad=ham(R);cut=(deg!=din).any();print(fn,'classes',K,'cut' if cut else 'complete','balance errors',bad,'bend range',X.min(),X.max(),'mean bend all webs %.2f'%np.average(X,weights=[1/R[i][1] for i in range(K)]))
        for t in (0,.02,.05,.1,.2,.3,.5,1,2,5):
            a=low(R,t);s='  t %.2f: lowest energy %+.3f bend %+.2f still the pocket %.2f swaps beside it %.1f'%(t,a[0],a[1],a[2],a[3])
            if cut: s+=' | open-edge version %+.3f bend %+.2f'%low(R,t,False)[:2]
            print(s)
        lo,hi=0,20
        def z(o):
            lo,hi=0.,50.
            if low(R,hi,o)[0]<0: return None
            for _ in range(30):
                m=(lo+hi)/2
                if low(R,m,o)[0]>0: hi=m
                else: lo=m
            return hi
        print('  t_c =',z(True),'(open edge:',z(False),')' if cut else ')')
