"""Independent time derivative and off-trajectory test of a local web change."""
from holdout import *
from testframe import fastsetup, folder,clock,step,grad,dot,DM
from metric import seed

def time_test(z):
    # Take a fourth-order centered numerical derivative along the actual
    # solution, then subtract the shift and lapse terms in the original chart.
    c=Control(.5);dt=.002
    f1=step(z,c,3,dt)
    f2=step(f1,c,3,dt)
    b1=step(z,c,3,-dt)
    b2=step(b1,c,3,-dt)
    dv=(8*(f1[1]-b1[1])-(f2[1]-b2[1]))/(12*dt)
    a,b=clock(z)
    _,connection,_=c.geometry(z[0])
    da=grad(a,c.length)
    hess=grad(da,c.length)-dot('kij,k->ij',connection,da)
    lie=2*sym(grad(b,c.length)@z[1])+sum(ext(b[...,i])*DM(z[1],i,c.length) for i in AX)
    normal=(dv-lie-2*hess)/ext(a)
    direct=c.readings(z[:2],3,normal)
    base=c.readings(z[:2],3)
    return dict(time_difference_peak=direct['curvature_peak'],peak_error=abs(direct['curvature_peak']-base['curvature_peak']),
                acceleration_difference=abs(normal-c.acceleration(*z[:2],3)).max())
def join(z,c):
    a=assemble(2,z,c,False,L=.5,vac=3)
    b=assemble(2,z,c,True,L=.5,vac=3)
    target=a['energy'](a['p'])
    y,row=adjust(a,b,target,a['M']@a['p'])
    row.update(center=c,net=abs(sum(b['energy'](y)-target))/a['vol'],delta=b['vol']/a['vol']-1)
    return row

if __name__=='__main__':
    src=folder/'control_20261225_220501_886297'
    out=folder/('endpoints_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out.mkdir()
    print(out,flush=True)
    fastsetup()
    for p in (0,1):
        z=np.load(src/f'n21_p{p}_s1_L3.npy')
        a=time_test(z)
        print(p,a,flush=True)
        write(out/f'p{p}_time.json',a)
        for label,x in [('start',seed(21,.5,3,.035,p)),('end',z[:2])]:
            rows=[join(x,c) for c in centers]
            print(label,[(float(r['initial']),float(r['final']),float(r['net'])) for r in rows],flush=True)
            write(out/f'p{p}_{label}.json',rows)
