"""Supplementary dephased means and neighbourhood test. No time discretisation."""
from four_way import *
def run(g,r,star=0):
    H,size,_=model(r,g)
    K,_,_=model('per_link_0.5',g)
    E=K.diagonal()*2
    if star:
        # Induced set of whole routes from class 1. Vary only the number of larger leaves.
        rows=[(u,v) for u,v,n,m,a,b in G if v<len(size)]
        keep=[0,1,2,3,*range(20,20+star)]
        cur=len(size)
        for u,v in rows:
            length=3 if size[u]==size[v] else 21
            if 1 in (u,v) and max(u,v)<20+star:keep.extend(range(cur,cur+length))
            cur+=length
        assert cur==len(E)
        H=H[keep,:][:,keep]
        E=E[keep]
        size=size[keep[:4+star]]
    odd=E%2==1
    B=H[~odd,:][:,odd].toarray()
    assert np.sum(B!=0)*2==H.nnz
    U,s,V=np.linalg.svd(B,full_matrices=False)
    def mean(tol):
        m=sum(s>tol)
        z=np.zeros(B.shape[0]);z[1]=1
        z-=U[:,:m]@U[1,:m]
        p=np.empty(len(E))
        blocks=np.r_[0,1+np.nonzero(abs(np.diff(s[:m]))>tol)[0]]
        p[~odd]=z**2+.5*np.sum(np.add.reduceat(U[:,:m]*U[1,:m],blocks,axis=1)**2,axis=1)
        p[odd]=.5*np.sum(np.add.reduceat(V[:m].T*U[1,:m],blocks,axis=1)**2,axis=1)
        assert abs(p.sum()-1)<1e-10
        c=p[:len(size)]
        return np.array([c.sum(),c[size>20].sum(),c[0],c@(size-20)/c.sum(),p@E])
    a=mean(1e-10)
    diff=max(abs(a-mean(1e-8)))
    print(g,r,star,'closed, up, down, delta N closed, delta bonds, tolerance sensitivity',a,diff,flush=True)
    return [g,r,star,*a,diff]
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',required=True)
    with open(parser.parse_args().output,'x',newline='') as f:
        w=csv.writer(f)
        w.writerow('graph rule star_up_leaves closed up down closed_delta_N excess_bonds tolerance_sensitivity'.split())
        for k in range(1,6):w.writerow(run('core','root',k))
        for g,r in [('core','root'),('marked','root'),('core','one_budget'),('core','equal_ends')]:
            w.writerow(run(g,r))
            f.flush()
