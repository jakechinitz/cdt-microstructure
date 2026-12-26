"""Volume coordinates: physical x becomes sqrt(m)*x, ordinary Euclidean norm."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from filtering import *
from scipy.sparse import csr_matrix,diags
def dest(label):
    d=here/datetime.now().strftime(label+'_%Y%m%d_%H%M%S_%f')
    d.mkdir();print(d.name,flush=True);return d

def mixing(g):
    b=code(g.w,g.vol)
    r=36+9*b
    t=(2/3)*g.w/(g.vol[:,None]*np.maximum(r[:,None],r[g.adj]))
    p=np.column_stack([1-t.sum(1),t])
    assert p.min()>=0
    s=np.sqrt(p);s[:,0]+=1
    s/=np.linalg.norm(s,axis=1)[:,None]
    # sorted lookup on reciprocal edges
    ix=np.full(g.adj.shape,-1,np.int32)
    for k in range(4):
        good=(g.adj[g.adj,k]==np.arange(len(g.vol))[:,None])
        ix[good]=k
    assert ix.min()>=0
    mat=csr_matrix((t.ravel(),g.adj.ravel(),np.arange(0,4*len(t)+1,4)),shape=(len(t),)*2)
    mat=mat+diags(p[:,0])
    return s,ix,mat
def gate(g,v,s,ix):
    v=2*s*(s*v).sum(1)[:,None]-v
    v[:,1:]=v[g.adj,1+ix]
    return 2*s*(s*v).sum(1)[:,None]-v
@njit
def adjoint(adj,pos,diff,n,ridge):
    # backpropagate the real, unrounded slope functional through the old graph
    N=len(pos);ans=np.zeros(N)
    for i in range(N):
        Q=np.empty(161,np.int32);back=np.empty(161,np.int32)
        Q[0]=i;back[0]=-1;end=1
        for j in range(53):
            for d in range(4):
                b=adj[Q[j],d]
                if b!=back[j]:
                    back[end]=Q[j];Q[end]=b;end+=1
        C=np.eye(3)*ridge;Y=np.empty((160,3))
        for j in range(160):
            for k in range(3):
                x=pos[Q[j+1],k]-pos[i,k]
                Y[j,k]=x-n*round(x/n)
            for k in range(3):
                for l in range(3):C[k,l]+=Y[j,k]*Y[j,l]
        p=np.linalg.solve(C,diff[i])
        for j in range(160):
            v=0.
            for k in range(3):v+=Y[j,k]*p[k]
            ans[Q[j+1]]+=v;ans[i]-=v
    return ans
def probe(a,g,rng):
    s,ix,Fm=mixing(g)
    rootmass=np.sqrt(g.vol)
    initial=rng.normal(size=len(s))+1j*rng.normal(size=len(s))
    data=initial.copy()
    logs=[];ref=initial/rootmass
    for _ in range(4):
        y=gate(g,np.column_stack([data,np.zeros_like(ix)]),s,ix)
        data=y[:,0];logs.append(y[:,1:]);ref=Fm@ref
    before=np.linalg.norm(initial)**2
    kept=np.linalg.norm(data)**2/before
    detail=sum(np.linalg.norm(z)**2 for z in logs)/before
    err=np.linalg.norm(data-rootmass*ref)/np.sqrt(before)
    h=0.
    for log in logs[::-1]:
        z=gate(g,np.column_stack([data,log]),s,ix)
        h=max(h,np.linalg.norm(z[:,1:])/np.sqrt(before))
        data=z[:,0]
    rev=np.linalg.norm(data-initial)/np.sqrt(before)
    assert max(err,rev,h,abs(kept+detail-1))<1e-11
    base=a.anchor[g.parent]+g.sub*a.mask.ravel()[g.parent]
    owner=np.r_[base,base+a.N]
    dx=g.pos-a.pos[owner]
    dx-=a.n*np.rint(dx/a.n)
    diff=np.zeros_like(a.pos)
    np.add.at(diff,owner,dx*g.vol[:,None])
    # F preserves the mass-weighted sum, hence T*1 = P*1
    vector=adjoint(a.adj,a.pos,diff,a.n,4.)/a.vol
    dot=lambda m,u,v:(u*v)@m/m.sum()
    vector-=vector@a.vol/a.vol.sum()
    vector/=np.sqrt(dot(a.vol,vector,vector))
    x=np.array([np.ones(len(vector)),vector])
    y=shift(x,gradients(a.adj,a.pos,x,a.n,4.),a.pos,g.pos,a.anchor,a.mask.ravel(),g.parent,g.sub,g.n,a.N,g.N)
    for _ in range(4):y=(Fm@y.T).T
    gram=(y*g.vol)@y.T/g.vol.sum()
    assert np.max(abs((x*a.vol)@x.T/a.vol.sum()-np.eye(2)))<1.e-11
    assert np.max(abs(y[0]-1))<1.e-11
    gain=np.sqrt(np.linalg.eigvalsh(gram)[-1])
    return dict(old=len(a.vol),new=len(g.vol),born=len(g.vol)-len(a.vol),visible=kept,stored=detail,forward=err,reverse=rev,cleared=h,gram=gram.tolist(),gain_lower=gain)
if __name__=='__main__':
    o=dest('unitary')
    for rule in ('threshold','seed'):
        n=15;rng=np.random.default_rng(646)
        prep=Update(coeff());a=prep(np.zeros((n,)*3,bool),settings)
        rows=[]
        for m in fronts(n,1201,rule):
            g=prep(m,settings);r=probe(a,g,rng)
            print(rule,r['new'],r['reverse'],r['gain_lower'],r['gram'][0][1],flush=True)
            rows.append(r);a=g
        save(o/(rule+'.json'),rows)
