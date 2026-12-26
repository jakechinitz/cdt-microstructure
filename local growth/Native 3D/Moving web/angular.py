"""Read both the original local angular density and its even spatial extrapolation."""
from testframe import *
from mirror import Both,inv

@lru_cache(maxsize=2)
def lattice(n):return Both(n,8.)

def angular(z,n):
    w=lattice(n)
    g,v=sample(z[:2],n)
    a=w.energy_field(g,v)
    b=inv(w.energy_field(inv(g),inv(v)))
    return a,(a+b)/2

def checkangles(z,n):
    a,b=angular(z,n)
    c,d=angular(z,2*n)
    ee=(4*d[::2,::2,::2]-b)/3
    return dict(n=2*n,raw=abs(c).max(),even=abs(d).max(),extrapolated=abs(ee).max())
if __name__=='__main__':
    out=folder/('angles_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out.mkdir()
    rows=[]
    for j in (5,10,20,41):
        z=np.load(folder.parent/'Readiness'/'frame_20261225_215517_955722'/f'n17j{j}.npy')
        for n in (12,16):
            r=checkangles(z,n)
            print(j,r,flush=True)
            rows.append(dict(j=j,**r))
    write(out/'angular.json',rows)
