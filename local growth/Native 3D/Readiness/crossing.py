"""Zero-vacuum propagation suite. Never runs a cosmological test."""
import os,sys,time,json,math
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
from datetime import datetime
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from fixtures import sample
from native import *
from collocated import Collocated
from metric import Control
from scipy.fft import fftn,ifftn,fftfreq
from numba import njit

@njit(cache=True)
def deficits(ids,q):
    d=np.full(len(q),2*np.pi)
    vol=np.empty(len(ids))
    y=np.zeros((4,4))
    pairs=((0,1,2,3),(0,2,1,3),(0,3,1,2),(1,2,0,3),(1,3,0,2),(2,3,0,1))
    for t in range(len(ids)):
        for m in range(6):
            i,j,a,b=pairs[m]
            y[i,j]=y[j,i]=q[ids[t,m]]
        u,v,w=y[0,1],y[0,2],y[0,3]
        p,r,s=(u+v-y[1,2])/2,(u+w-y[1,3])/2,(v+w-y[2,3])/2
        det=u*v*w+2*p*r*s-u*s*s-v*r*r-w*p*p
        if det<=0 or u*v<=p*p: raise ValueError('invalid simplex')
        vol[t]=np.sqrt(det)/6
        for m in range(6):
            i,j,a,b=pairs[m]
            e=y[i,j]
            z=e*(y[i,a]+y[i,b]-y[a,b])/2-(e+y[i,a]-y[j,a])*(e+y[i,b]-y[j,b])/4
            d[ids[t,m]]-=math.atan2(np.sqrt(det*e),z)
    return d,vol

class Fast(Collocated):
    def angles(self,g):
        q=self.edge_map(g)*self.dx**2
        if not np.isfinite(q).all() or q.min()<=0:raise ValueError('edge')
        d,v=deficits(self.ids,q.ravel())
        return np.sqrt(q),d.reshape(q.shape),v

def start(n,L=8.,amp=.15):
    xyz=np.indices((n,)*3)*2*np.pi/n
    A=np.zeros((n,n,n,3,3))
    for i,(a,b,d) in enumerate([(1,-1,0),(0,1,1),(1,0,-1)]):
        k=np.array([a,b,d])
        u=EYE[np.argmin(abs(k))]
        v=np.cross(k,u)/np.sqrt(2)
        ph=np.einsum('i,i...->...',k,xyz)+[.7,-.45,1.22][i]
        A+=ext(amp*np.cos(ph)*[.8,.65,.95][i])*(np.outer(u,u)-np.outer(v,v))
        A+=ext(amp*np.sin(ph)*[.5,-.7,.42][i])*(np.outer(u,v)+np.outer(v,u))
    k=2*np.pi*fftfreq(n,L/n)
    k2=sum(x*x for x in np.meshgrid(k,k,k,indexing='ij'))
    k2[0,0,0]=np.inf
    psi=np.ones(A.shape[:3])
    sq=trace(A@A)
    for _ in range(100):
        m=np.mean(sq*psi**-7)/np.mean(psi**5)
        y=1-ifftn(fftn((m*psi**5-sq*psi**-7)/8)/k2).real
        if abs(y-psi).max()<2e-14:break
        psi=y
    else:raise ValueError('constraint solve')
    g=ext(psi**4)*EYE
    return np.stack((g,2*(np.sqrt(m/6)*g+ext(psi**-2)*A)))

def output(label):
    out=here/(label+'_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out.mkdir()
    print(out.name,flush=True)
    return out

def write(path,data):
    with path.open('x') as f:json.dump(data,f,indent=2,allow_nan=False,default=lambda x:x.tolist())

def qualify():
    w=Fast(8,8)
    ref=Collocated(8,8)
    g,v=sample(start(9),8)
    g=g+.08*v
    a,b=w.angles(g),ref.angles(g)
    err=max(abs(u-y).max() for u,y in zip(a,b))
    dyn=abs(w.acceleration(g,v,0)-ref.acceleration(g,v,0)).max()
    if max(err,dyn)>1e-10:raise ValueError('angle disagreement')
    return dict(angles=err,acceleration=dyn)

def run(out,n,per,amp=.15,L=8.,until=16,interval=.4):
    w=Fast(n,L)
    c=Control(L)
    z=sample(start(n+1,L,amp),n)
    dt=interval/per
    rows=[]
    elapsed=reach=0.
    name=f'n{n}_s{per}'
    begin=time.perf_counter()
    for j in range(int(round(until/interval))+1):
        if j:
            stamp=time.perf_counter()
            for i in range(per):z=w.step(*z,0,dt)
            elapsed+=time.perf_counter()-stamp
        a=w.readings(*z,0)
        b=c.readings(sample(z,n+1),0)
        speed=1/(b['max_spacing']*(n+1))
        if j:reach+=interval*min(speed,rows[-1]['speed'])
        row=dict(t=j*interval,reach=reach,speed=speed,angular=a['balance'],energy=b['energy'],momentum=b['momentum'],
                 volume=a['V'],shear=b['max_shear'],total=a['energy'],step_seconds=elapsed/max(1,j*per))
        rows.append(row)
        worst=max(row[k] for k in ('energy','momentum','angular'))
        if j%5==0 or j==1:print(name,j,round(reach,3),round(worst,7),round(row['step_seconds'],4),flush=True)
        if j%5==0 or worst>.05:
            np.save(out/f'{name}_j{j}.npy',z)
        if worst>.05 or (reach>=1 and j%5==0):break
    info=dict(n=n,amp=amp,dt=dt,seconds=time.perf_counter()-begin,rows=rows)
    write(out/(name+'.json'),info)
    print('finish',name,round(info['seconds'],2),flush=True)
    return info

if __name__=='__main__':
    out=output('crossing')
    write(out/'equivalence.json',qualify())
    for n,per in [(20,4),(24,4),(20,8)]:
        run(out,n,per)
