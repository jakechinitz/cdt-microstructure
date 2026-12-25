"""Necessary positivity tests for full outgoing linearized matches."""
from sew_exterior import *
from scipy.optimize import linprog
from scipy.sparse import vstack,eye,hstack
def system():
    a=Assembly();x=allpost(a)
    l=start(x,caps()[0][0]);g,H=local(x,l)
    R=np.column_stack([a.calc(start(x,z[0]))[1] for z in caps()])
    c=x.controls;t=x.targets
    J=H[t][:,c].tocsr()
    J.data[abs(J.data)<1.e-10]=0.;J.eliminate_zeros()
    # Testing z = final squared lengths with J z = J z0 - g.
    rhs=(J@l[c])[:,None]-R[t]
    return a,x,J,rhs,l,c
def certificate():
    a,x,J,rhs,l,c=system()
    print('nonnegative feasibility test',J.shape,J.nnz,flush=True)
    for i in range(3):
        b=rhs[:,i]
        # Search for a strict separator of b from the positive cone generated
        # by the columns. Avoid treating an optimizer status as a proof.
        res=linprog(b,A_ub=-J.T,b_ub=np.zeros(len(c)),bounds=(-1,1),
                    method='highs',options={'time_limit':12.})
        print('ABC'[i],res.message,flush=True)
        if res.success:
            y=res.x
            print('scalar product with rhs, minimum column test',b@y,min(J.T@y),'other branches',rhs.T@y,flush=True)
            if b@y<-.001:
                print('minimum needed max squared length from roundoff slack',(-b@y)/max(1e-30,sum(np.maximum(-(J.T@y),0.))),flush=True)
if __name__=='__main__':certificate()
