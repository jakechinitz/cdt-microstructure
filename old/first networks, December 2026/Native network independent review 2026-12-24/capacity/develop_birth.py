"""Determinant search for a flat reference history with an actual skew face."""
from birth_solve import *
def continue_layout(k=.35):
    Y=np.load('planar_seed.npy')
    r=rim+[i+51 for i in rim]
    target=np.full(len(c),.004)
    for frac in np.arange(.1,1.01,.1):
        Y[r,2]=start(-frac,k)[r,2]
        Y=solve(Y,target,maxiter=400)
    Y=solve(Y,target,sm=.001,maxiter=1500)
    assert check_solution(Y)
    Y[:,2]*=k
    return Y
if __name__=='__main__':
    p=Path('birth_fit.npy')
    Y=continue_layout()
    print('min det after rescale, time range of 44 inside vertices',min(-sign*det(Y)), np.min(np.delete(Y[:51,3],rim+[20])),max(Y[:51,3]))
    if not p.exists():np.save(p,Y)
