"""Evolve first moments of a Hermitian nearest-volume generator.
External release histories and normalization from release_front, no response update from that module.
"""
from release_front import path,eta,c0,a0
import csv, numpy as np, math
from scipy.integrate import cumulative_trapezoid
# 8 pi G0/3 = 1
D=2.25  # 6 pi G0
def experiment(F,v,block=1.e10):
    # u is volume of block divided by today's coordinate size. E/bar = e.
    # E is geometric kinetic + vacuum. Its explicit time dependence gives de=u dL.
    u0=a0**3
    n0=u0*block/v-.5
    # geometric-distribution SU(1,1) coherent state on the half-ladder,
    # multiplicity r identical independent collective modes, not a count of specific cells.
    # Here use one mode to test mean only.
    norm=.5
    x0=u0*block/v;z0=math.sqrt(x0*x0-norm*norm)
    # K1(0) fixed by <E>=-block. K2 selects the outgoing state.
    k10=x0-block*v/(2*D)
    if abs(k10)>=z0:raise ValueError("No expanding initial state at that packet size")
    # Avoid subtracting nearly equal squared moments.
    J0=math.sqrt(4*D*u0-v*v-(2*D*norm/block)**2)
    # Integrate dJ/dt=(4DL-v^2 L^2)u+(v^2 L-2D)e and du/dt=J.
    # Parametrize trajectory by monotone a to evaluate all input knots exactly.
    # Integrate squared J, and clock time separately. No target H or birth intensity used.
    a=np.r_[np.geomspace(a0,3,145000),1/np.linspace(31,1,len(F))]
    a=np.unique(a);u=a**3
    val=np.interp((31-1/a)*100,np.arange(len(F)),F)
    e=-1.+c0*(-np.expm1(-eta*val))
    L=cumulative_trapezoid(1/u,e,initial=0.)
    accel=(4*D*L-v*v*L**2)*u+(v*v*L-2*D)*e
    j2=J0**2+2*cumulative_trapezoid(accel,u,initial=0.)
    assert j2.min()>0.
    J=np.sqrt(j2)
    t=cumulative_trapezoid(1/J,u,initial=0.)
    # independent reference used only after integrating dynamics
    rho=L-e/u; H0=np.sqrt(rho); H=J/(3*u)
    href=cumulative_trapezoid(1/(3*u*H0),u,initial=0.)
    aref=np.interp(t[t<=href[-1]],href,a)
    err=np.max(abs(a[:len(aref)]/aref-1))
    casimir=9*u**2*rho-(v*u*rho)**2-(2*D*norm/block)**2
    omega2=4*D*L[-1]-v**2*L[-1]**2
    idx=np.searchsorted(a,1.)
    return [v,n0,max(abs(H/H0-1)),err,H[idx],H0[idx],np.sqrt(omega2)/3,np.sqrt(L[-1]),max(abs(j2/casimir-1)),t[-1]],np.c_[a,t,J,H,L,href,H0]
if __name__=="__main__":
    arr=np.load(path,allow_pickle=False)
    with open('pair_cosmos.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow("input v n0 peak_H_err peak_a_err H_today ref_today H_late ref_late invariant_err t_at_a3".split())
        for i,F in [('mean',arr.mean(0)),*enumerate(arr),('no_release',np.zeros(arr.shape[1]))]:
            for v in ([.01,.003,.001,.0003,.0001] if i=='mean' else [.001]):
                r,track=experiment(F,v)
                print(i,np.array(r).round(9),flush=True)
                w.writerow([i,*r])
                if i=='mean' and v==.001:
                    with open('pair_clock.csv','x') as h:
                        np.savetxt(h,track[np.linspace(0,len(track)-1,1001).astype(int)],delimiter=',',header="a,t,J,H,vacuum,ref_t,ref_H",comments='')
