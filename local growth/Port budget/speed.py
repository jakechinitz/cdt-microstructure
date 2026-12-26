"""Static-flux calibration for each period-three reference tile."""
from ports import *
from scipy.sparse.linalg import splu
from scipy.optimize import least_squares
def flux(g,w,reg=False):
    n=g.n
    links=g.links;N=g.N
    r=(g.x[links]-g.y[:,None,:]+n/2)%n-n/2
    def div(z):return np.vstack([z.reshape(-1,3)[g.rev].sum(1),-z.sum(1)])
    f=div(w[:,:,None]*r)
    M=csr_matrix((w.ravel(),links.ravel(),np.arange(0,4*N+1,4)),shape=(N,N))
    from scipy.sparse import diags,bmat
    mat=bmat([[diags(M.sum(0).A1),-M.T],[-M,diags(M.sum(1).A1)]],format='csc')
    correct=np.zeros_like(f)
    correct[1:]=splu(mat[1:,1:]).solve(-f[1:])
    correct-=np.average(correct,axis=0,weights=g.vol)
    edge=r+correct[links]-correct[N:,None,:]
    assert abs(div(edge*w[:,:,None])).max()<1.e-10
    P=edge.reshape(-1,3)@F.T
    return 4*P.T@(P*w.reshape(-1,1))/g.vol.sum(),correct
def weights(g,b):
    return g.w*np.r_[b[0],np.repeat(b[1],3)][None,:]
def fit(r):
    g=Mesh(stage(3,r))
    def residual(z):
        D,c=flux(g,weights(g,np.exp(z)))
        return (D-np.eye(3)).ravel()
    s=least_squares(residual,[0.,0.],bounds=(-4.,4.),gtol=1.e-12)
    b=np.exp(s.x)
    D,c=flux(g,weights(g,b))
    return b,D,c
if __name__=='__main__':
    for r in range(-1,4):
        b,D,c=fit(r)
        print('stage',r,'bare speed squared',np.linalg.eigvalsh(residual0:=flux((tile:=Mesh(stage(3,r))),tile.w)[0]),'fit',b,'new',np.linalg.eigvalsh(D),'max move',abs(c).max())
