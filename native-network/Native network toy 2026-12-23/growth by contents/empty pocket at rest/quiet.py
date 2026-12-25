from solve import *
from scipy.optimize import lsq_linear
sl,L=slices()
def test(w,x,name):
    o=w.ev(x);M=np.hstack([o['JR'].T,(o['JA']/AF).T]);sc=np.linalg.norm(o['JR'].T,axis=0).mean()
    # equal clocks
    one=o['JR'].T@np.ones(w.nv);mu=np.linalg.lstsq(o['JA'].T/AF,-one,rcond=None)[0];eq=np.linalg.norm(one+o['JA'].T/AF@mu)/np.sqrt(w.nv)/sc
    # best positive clocks, average 1
    A=np.vstack([M,1e3*np.r_[np.ones(w.nv)/w.nv,np.zeros(w.nf)]]);b=np.r_[np.zeros(w.ne),1e3];lb=np.r_[np.full(w.nv,1e-6),np.full(w.nf,-np.inf)]
    s=lsq_linear(A,b,bounds=(lb,np.inf),tol=1e-12,max_iter=300);N=s.x[:w.nv];best=np.linalg.norm(M@s.x)/np.linalg.norm(N)/sc
    print('%-22s leftover pull: equal clocks %.2e, best positive clocks %.2e | clock range %.3g..%.3g | smallest singular value %.2e'%(name,eq,best,N.min(),N.max(),np.linalg.svd(M,compute_uv=False)[-1]),flush=True)
w0=W(sl[0]);w1=W(sl[1]);_,xr,_=setup(1)
test(w0,np.log([L[k] for k in w0.keys]),'flat crystal')
rng=np.random.default_rng(3)
for f in ('d_1A_0_0','d_1A_0.02_1','fr_A3_0_0','fr_A2_0_0'): test(w1,np.load(f+'.npy'),f)
