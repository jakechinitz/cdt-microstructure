import csv,numpy as np,sys
from cap_data import groups,read
from capped import data
from zones import dirs
from analyze import rhat
from time_probe import forms,pencil
from pathlib import Path
from scipy.linalg import eigvalsh
pi=np.pi
def shape(folder,s,L):
    V,G,F,cap,B=data(s)
    pts=[];tr=[];n0=3*L;times=np.arange(-n0,n0+1)
    for i in range(3):
        f=np.load(Path(folder)/f'c{s}_{L}_{i}.npz')
        X=f['m'];U=f['tr']
        tr.append(U)
        M=f['config'][0]
        for row,t in zip(X,U):
            x=row[:int(t[0])];v=V[x];n=len(x)
            assert abs(v.sum()-v[0]+2*cap-t[2])<.001
            assert n<2*n0-1
            # Spatial volume interpolated to a common midpoint between the caps.
            p=np.interp(times+(n-1)/2,np.arange(n),v,left=0,right=0)
            on=v>.1*v.max()
            num=((~on[:-1])&on[1:]).sum()
            bend=(G[x[1:],x[:-1]].sum()*1.995+2*B)*4*pi
            pts.append([p,v.max(),v.sum()**2/(v@v),num,bend,x.max(),np.sum(x[1:-1]==4)])
    tr=np.array(tr)
    ar=np.array([q[0] for q in pts])
    y=ar.mean(0);h,w,c,b,m,revisit=np.array([q[1:] for q in pts]).T
    D=tr[:,:,0]-1;E=tr[:,:,1];U=tr[:,:,2]
    R=(3*U.mean()/(8*pi**2))**.25
    pred=2*pi**2*R**3*np.cos(np.minimum(abs(times)/R,np.pi/2))**3
    err=np.linalg.norm(pred-y)/np.linalg.norm(y)
    sd=np.linalg.norm(ar.std(0))/np.linalg.norm(y)
    r=max(rhat(x.reshape(3,-1)) for x in [D,E,U,h,w])
    names=f'{folder}_{s}_{L}'
    dest=Path('cap_profiles');dest.mkdir(exist_ok=True)
    if not (dest/(names+'.npz')).exists():np.savez_compressed(open(dest/(names+'.npz'),'xb'),mean=y,sd=ar.std(0),pred=pred,t=times,raw=ar[::100])
    return [U.mean(),U.mean()/M,R,D.mean(),D.std(),D.mean()/(np.pi*R),w.mean(),y.max(),err,sd,(c==1).mean(),b.mean()/(16*pi**2*R**2),r,m.max(),revisit.mean()]
def measure(folder,s,L,z,mats):
    V,G,F,cap,B=data(s);u=dirs(4,s)
    stats=[]
    for x in read(folder,s,L):
        U=V[x[:-1]].sum()+2*cap
        R=(3*U/(8*pi**2))**.25
        form=[a[:-1] for a in forms(z,x)]
        assert abs(form[0].sum()+2*cap-U)<1.e-6*U
        ev,mass=pencil(form,False,R,cap)
        e0,_=pencil([*form[:3],form[0]],False,R,cap)
        low=form[0]<.01*form[0].max()
        if mats is not None:
            ax=np.minimum(x[1:],x[:-1]);step=abs(np.diff(x))
            K,H=mats[ax,step].sum(0)
            K+=np.eye(4)*2*cap;H+=u.T@u*(2*cap/12)
            # Trace over four spatial gradients plus that of the global embedding coordinate z is 4 everywhere (zero axial gradient on each cap).
            heights=np.load(f'joint_{s}.npz')['h'][x[1:],x[:-1]]
            assert abs(np.trace(K)+form[3]@(heights**2)-4*U)<1e-6*U
            space=eigvalsh(K,H)*R**2
        else:space=np.full(4,np.nan)
        stats.append([*ev,*e0,mass[low].sum(),*space,space.mean(),space.std()/space.mean()])
    return np.array(stats)
if __name__=='__main__':
    with open(sys.argv[1],'x',newline='') as f,open(sys.argv[2],'x',newline='') as a:
        wr=csv.writer(f);raw=csv.writer(a)
        keys='rad1 rad2 rad3 unit1 unit2 unit3 lowmass cart1 cart2 cart3 cart4 cartmean cartcv'.split()
        wr.writerow('folder seed L total ratio R duration duration_sd pi_ratio width peak error spread one bend rhat high interior_floor'.split()+keys)
        raw.writerow(['folder','seed','L','sample',*keys])
        for s in ([4] if 'holdout' in sys.argv[1] else range(4)):
            z=dict(np.load(f'cap_forms_{s}.npz'))
            mats=np.load(f'ambient_{s}.npz')['m'] if len(sys.argv)==3 else None
            for folder,seed,L in groups():
                if seed!=s:continue
                base=shape(folder,s,L)
                arr=measure(folder,s,L,z,mats)
                for i,row in enumerate(arr):raw.writerow([folder,s,L,i,*row])
                vals=arr.mean(0)
                print(folder,s,L,np.round([base[5],base[8],base[11],base[12],*vals[:3],*vals[11:]],4),flush=True)
                wr.writerow([folder,s,L,*base,*vals]);f.flush()
