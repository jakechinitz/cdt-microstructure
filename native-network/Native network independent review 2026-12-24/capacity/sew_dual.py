"""Lower bounds on any correction solving the product linearization.
All coefficients and lengths are dimensionless. No large-step perturbative
solution is promoted to a new geometry."""
from sew_bounds import system
from sew_moving import np,local
from scipy.sparse import eye
from scipy.sparse.linalg import splu
def main():
    a,x,J,b,l,c=system()
    J=local(x,l)[1][x.targets][:,c].tocsr()
    R=J@l[c,None]-b
    P=J.multiply(l[c]).tocsr()
    # Any y with P^T y nonzero gives a dual certificate for relative corrections.
    # If P d = -R, then ||d||_infty >= |y^T R|/||P^T y||_1.
    # Iteratively reweighted quadratic solves search for good certificates.
    masks=[np.ones(len(c)),np.full(len(c),1.),np.ones(len(c))]
    scores=np.zeros(3)
    for it in range(7):
        for k in range(3):
            if it==0 and k>0: y=Y[:,k]
            else:
                W=P.multiply(masks[k]).tocsr()
                M=(W@P.T+1.e-10*eye(P.shape[0])).tocsc()
                lu=splu(M,permc_spec='MMD_AT_PLUS_A')
                if it==0:
                    Y=lu.solve(R)
                    y=Y[:,0]
                else:y=lu.solve(R[:,k])
            vals=abs(P.T@y)
            norm=vals.sum()
            masks[k]=1/(vals/vals.max()+10**(-2-it*.4))
            scores[k]=max(scores[k],abs(R[:,k]@y)/norm)
            if it==0:
                print('relative correction norms, primal residual',k,np.linalg.norm(vals),vals.max(),np.linalg.norm(P@(P.T@y)-R[:,k]),flush=True)
                # A direct check of the ridge solution.
                trial=l.copy();trial[c]-=l[c]*(P.T@y)
                print('negative or zero squared lengths of trial',sum(trial[c]<=0),flush=True)
        print('iteration',it,'necessary max fractional squared length change, A B C',scores,flush=True)
if __name__=='__main__':main()
