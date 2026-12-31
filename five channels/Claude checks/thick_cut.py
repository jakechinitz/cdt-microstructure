exec(open('/tmp/cut.py').read().split("if __name__=='__main__':")[0])
from scipy.sparse import coo_matrix,csr_matrix
from scipy.sparse.csgraph import maximum_flow,breadth_first_order,shortest_path
rng=np.random.default_rng(3)
def adj(cells):
    c=np.sort(cells,1);k=c.shape[1];F=np.concatenate([np.delete(c,i,1) for i in range(k)]);o=np.tile(np.arange(len(c)),k)
    s=np.lexsort(F.T[::-1]);F=F[s];o=o[s];e=(F[1:]==F[:-1]).all(1);a=o[:-1][e];b=o[1:][e];n=len(c)
    d=np.ones(2*len(a),np.int32);return csr_matrix(coo_matrix((d,(np.r_[a,b],np.r_[b,a])),shape=(n,n)))
def cut(A,c=2,frac=.3):
    n=A.shape[0];r=[];big=10**6
    o=breadth_first_order(A,0,return_predecessors=False)
    if len(o)<n:A=A[o][:,o].tocsr();n=len(o)
    for s in rng.integers(0,n,c):
        far=breadth_first_order(A,int(s),return_predecessors=False)[-1];oa=breadth_first_order(A,int(far),return_predecessors=False);m=int(frac*n);X=oa[:m]
        ob=breadth_first_order(A,int(oa[-1]),return_predecessors=False);inX=np.zeros(n,bool);inX[X]=True;Y=ob[~inX[ob]][:m]
        lab=np.arange(n)+2;lab[X]=0;lab[Y]=1;_,lab=np.unique(lab,return_inverse=True);C=A.tocoo();u,v=lab[C.row],lab[C.col];k=u!=v;N=lab.max()+1
        B=csr_matrix(coo_matrix((C.data[k].astype(np.int32),(u[k],v[k])),shape=(N,N)));B.sum_duplicates();B=csr_matrix((B.data.astype(np.int32),B.indices.astype(np.int32),B.indptr.astype(np.int32)),shape=(N,N));r.append(maximum_flow(B,0,1).flow_value)
    return np.mean(r)
def web(w,ms=(1,2,4,8)):
    t,q=w;T=t[q];lo=T.min(1);hi=T.max(1);K=t.max()+1;lay=np.where(hi-lo>1,hi,lo)
    S={tt:s for tt,s in slices(t,q,K)};n=np.array([len(S.get(k,())) for k in range(K)]);out=[]
    best=np.argsort(-n)[:3];out.append(np.mean([cut(adj(np.array(sorted(S[k]))),2)/smooth(n[k],.3) for k in best]))
    for m in ms:
        tot=[n[np.arange(a,a+m+1)%K].sum() for a in range(K)];a=int(np.argmax(tot));L_=np.arange(a,a+m)%K;c=q[np.isin(lay,L_)];nb=np.mean(n[np.arange(a,a+m+1)%K]);out.append(cut(adj(c),2 if m<8 else 1)/(m*smooth(nb,.3)))
    return np.array(out)
if __name__=='__main__':
    t0=time.time();C=np.mean([web(from_npz(H+'exchange5_O50k01/block_00000000/%d.npz'%i)) for i in(0,2)],0);print('regular web, raw:',C.round(3),'%.0fs'%(time.time()-t0),flush=True)
    def rep(lab,W):
        a=np.array([web(w) for w in W])/C;m=a.mean(0);e=a.std(0,ddof=1)/len(a)**.5 if len(a)>1 else m*0;print('%-20s slice %.2f | thick 1: %.2f  2: %.2f  4: %.2f  8: %.2f (+-%.2f) | gain %.1f  %.0fs'%(lab,*m,e[-1],m[-1]/m[0],time.time()-t0),flush=True)
    E=[8000,10000,12000,12700];G='ordinary5_Grown32k01/measurement/block_%08d/%d.npz'
    P=lambda i:[from_npz(H+'exchange5_O50k01R1/block_%08d/%d.npz'%(e,i)) for e in E if os.path.exists(H+'exchange5_O50k01R1/block_%08d/%d.npz'%(e,i))]
    rep('r=5 64k C40 start',P(1));rep('r=5 64k C15 start',P(3))
    for i in(0,1):rep('r=5 32k web %d'%(i+1),[from_npz(H+G%(b,i)) for b in(120000,160000,200000)])
    for r in('M64','R64'):
        F=sorted(os.listdir(L+r+'/snapshots'),key=lambda n:int(re.findall(r'\d+',n)[0]))[-13::4];W=[]
        for f in F:W.append(from_json(L+r+'/snapshots/'+f));gc.collect()
        rep('r=3 64k '+r,W)
