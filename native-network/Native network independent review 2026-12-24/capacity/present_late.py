"""Numerical dephased mean on core. Longer finite windows at outer boundary."""
from present_boundary import *
def core():
    H,S,E,*rest=model('core','shared')
    even=E%2==0;N=len(S)
    U,s,V=np.linalg.svd(H[even,:][:,~even].toarray(),full_matrices=False)
    def mean(tol):
        m=sum(s>tol)
        group=np.r_[0,1+np.flatnonzero(abs(np.diff(s[:m]))>tol)]
        def measure(A):
            return .5*(np.add.reduceat(A*U[1,:m],group,axis=1)**2).sum(1)
        z=np.zeros(U.shape[0]);z[1]=1;z-=U[:,:m]@U[1,:m]
        P=np.empty(len(E))
        P[even]=measure(U[:,:m])+z**2;P[~even]=measure(V[:m].T)
        assert abs(P.sum()-1)<1e-10
        return np.array(scores([P[1],sum(P[2:20]),sum(P[20:N]),0,P[0],sum(P[N:]),P@E]))
    x=mean(1e-10);diff=abs(x-mean(1e-8)).max()
    print('core spectral',x,'grouping sensitivity',diff,flush=True)
    return x,diff
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--output',required=True)
    with open(a.parse_args().output,'x',newline='') as f:
        w=csv.writer(f);w.writerow('model window_pi same rearranged up30 up40 down10 unfinished bonds closed_N diff'.split())
        for name in ['outer','all_cuts']:
            H,S,E=probe(name)
            P,err=propagation(4*H,S,E,4096)
            for j in range(8):
                y=P[512*j:512*j+513]
                v=simpson(y,axis=0)/512
                diff=abs(v-simpson(y[::2],axis=0)/256).max()
                assert diff<1e-5
                w.writerow([name,2*j,*scores(v),diff]);f.flush()
                print(name,2*j,np.round(scores(v),6),flush=True)
            del H
        x,diff=core()
        w.writerow(['core','spectral',*x,diff])
