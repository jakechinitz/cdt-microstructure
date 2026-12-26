"""Linear stationarity of the body diagonal on an orthogonal background.
Probe only. No change to the persisted solver."""
from native import AX, lift as original
import numpy as np

def stationary(x,adj=False):
    if adj:
        z=x.copy()
        a=x[...,6]/2
        for i in AX:
            v=np.roll(a,-1,axis=i)
            z[...,6-(1<<i)]+=a+v
            for j in AX:
                if j!=i:z[...,(1<<j)-1]-=v
        z[...,6]=0
        return original(z,True)
    z=original(x)
    z[...,6]=0
    for i in AX:
        p=z[...,6-(1<<i)]
        u=sum(z[...,(1<<j)-1] for j in AX if j!=i)
        z[...,6]+=(p+np.roll(p-u,1,axis=i))/2
    return z

if __name__=='__main__':
    import waves
    waves.Web.edge_map=staticmethod(stationary)
    z=waves.survey()
    z.pop('dispersion')
    print(z)
    A=waves.symbol(waves.stencil(),np.array([[0.,np.pi,np.pi]]))[0]
    print(A.real.round(6))
