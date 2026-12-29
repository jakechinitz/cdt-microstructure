from metrics import *
from strict import *
from trade_check import read as graph
from collections import defaultdict
def packs():
    q=defaultdict(list)
    for r in csv.DictReader(open('cuts_exact.csv')):
        if r['stem'].endswith('_0'):continue
        q[r['mode'],r['stem']].append(tuple(map(int,r['vertices'].split())))
    return q
def verify_slices(p,f,y,d,cuts):
    # Test every candidate clock against the exact preimage of each phase.
    t=y[p]+f.astype(object)*d
    phases=set()
    for F in cuts:
        value=y[F[0]]%d
        if any(y[x]%d!=value for x in F) or value in phases:return False
        phases.add(value);faces=set()
        for s,z in zip(p,t):
            low=min(z);high=max(z);v=low+(value-low)%d
            if v>high:continue
            if v+d<=high or low<v<high:return False
            G=tuple(sorted(int(i) for i,h in zip(s,z) if h==v))
            if not set(G)<=set(F):return False
            if len(G)==4:faces.add(G)
        if faces!=set(C(sorted(F),4)):return False
    return True
def run(mode,name,chosen,attempt='full'):
    stem=name if mode=='turn' else '../Local mixing/'+name
    p,sg,f,G,H=mesh(stem);n=len(p);v=p.max()+1
    vert=np.unique(np.loadtxt(stem+'.txt',dtype=int)[:,:5])
    W=graph(stem)[2];ix={int(x):i for i,x in enumerate(vert)}
    cuts=[tuple(ix[x] for x in seq) for seq in chosen]
    parent=np.arange(v);u0=np.zeros(v,dtype=int)
    for F in chosen:
        i=F[0]
        for j in F[1:]:
            parent[ix[j]]=ix[i];u0[ix[j]]=-W[i,j]
    _,idx=np.unique(parent,return_inverse=True);idx=idx.ravel();l=idx.max()+1
    a=sg.sum(1)[:,1:].astype(float)
    a/=np.sqrt(-np.einsum('ni,nij,nj->n',a,G,a))[:,None]
    e,Q=np.linalg.eigh(H+a[:,:,None]*a[:,None,:])
    B=(Q[:,:,1:]*np.sqrt(e[:,None,1:])).transpose(0,2,1)
    L=np.concatenate((a[:,None,:],B),axis=1)
    L5=np.concatenate((-L.sum(axis=2,keepdims=True),L),axis=2)
    M=sp.coo_matrix((L5.ravel(),(np.arange(4*n).repeat(5),np.repeat(idx[p],4,axis=0).ravel())),shape=(4*n,l)).tocsc()[:,1:]
    A=sp.hstack((-M,sp.csc_matrix(np.tile([1.,0,0,0],n)[:,None])),format='csc')
    b=np.einsum('nij,nj->ni',L5,f+u0[p]).ravel()
    P=sp.csc_matrix((l,l));c=np.zeros(l);c[-1]=-1.
    s=cb.DefaultSettings();s.verbose=False;s.max_threads=1;s.max_iter=220
    s.tol_gap_abs=1.e-13;s.tol_gap_rel=1.e-13;s.tol_feas=1.e-13;s.static_regularization_constant=1.e-12
    cones=[cb.SecondOrderConeT(4) for i in range(n)]
    success=False
    for scale in (1.,100.,1.e4):
        sol=cb.DefaultSolver(P,c,A,b*scale,cones,s).solve()
        upper=-sol.obj_val_dual/scale
        x=np.r_[0.,np.array(sol.x)[:l-1]]/scale
        for den in (10**14,10**16,10**18):
            y=np.array([round(float(z)*den) for z in x],dtype=object)[idx]+u0.astype(object)*den
            if exact(stem,y,den) and verify_slices(p,f,y,den,cuts):
                with open(f'{mode}_{name}_{attempt}.clk','x') as out:print(den,*y,file=out)
                success=True;break
        if success or upper< -1.e-7:break
    print(mode,name,len(chosen),success,round(upper,10),flush=True)
    return dict(mode=mode,stem=name,count=len(chosen),certified=success,dual_estimate=upper)
if __name__=='__main__':save('levels.csv',[run(mode,s,q) for (mode,s),q in packs().items()])
