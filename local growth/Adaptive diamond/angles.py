"""Previous angular energy diagnostic at initial and final samples.
This interpolates the metric to a separate tetrahedral subdivision."""
from model import *
from mirror import Both,inv
def check(z,vac,res=16):
    val=[]
    for n in (res,res*2):
        u=Both(n,L)
        state=z[:2]
        for axis in (1,2,3):state=resample(state,n,axis=axis)
        g,v=state
        f=u.energy_field(g,v)+vac
        r=inv(u.energy_field(inv(g),inv(v)))+vac
        val.append((f+r)/2)
    return dict(res=res,coarse=abs(val[0]).max(),raw=abs(f).max(),fine=abs(val[1]).max(),extrapolated=abs((4*val[1][::2,::2,::2]-val[0])/3).max())
if __name__=='__main__':
    out=newdir('angles');results={}
    for fn in sorted(home.glob('local_*/final.npz'))+sorted(home.glob('shear_*/final.npz')):
        if fn.parent.name.startswith('local'):
            s=json.loads((fn.parent/'settings.json').read_text())
            n=s['initial'];vac=s['vac'];initial=seed(n,vac,s['pattern'])
        else:
            vac=3
            n=json.loads((fn.parent/'check_150.json').read_text())['rows'][0]['n']
            initial=seed(n,3,1,.035,1.5)
        with np.load(fn) as f:z=f['state']
        results[fn.parent.name]=dict(start=check(initial,vac,n+1),end=check(z,vac,n+1))
        print(fn.parent.name,results[fn.parent.name],flush=True)
        save(out/(fn.parent.name+'.json'),results[fn.parent.name])
