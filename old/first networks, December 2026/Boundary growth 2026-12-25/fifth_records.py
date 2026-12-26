"""Control with a perfect record of each prior shape, keeping placements within a parent coherent."""
from fifth_reduce import earlier,root,np,diags
from scipy.sparse import load_npz
F,A=earlier()
G=[m.T@diags(a.astype(float))@m for m,a in zip(F,A[1:])]+[load_npz(root/'gram.npz')]
p=np.ones(1)
for i,g in enumerate(G):
    v=g.diagonal()@(p/A[i])
    print((i+1)*10,'squared',v,'relative',(v/480)**.5)
    if i<3:
        p=A[i+1]*(F[i].multiply(F[i])@(p/A[i]))/v
        assert abs(sum(p)-1)<1e-10
