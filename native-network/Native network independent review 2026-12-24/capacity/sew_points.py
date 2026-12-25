"""Project the full vacuum variation onto the 20 original cage points.
The spatial conformal probes keep strut and prism diagonal lengths fixed."""
from sew_spacetime import *
def probe():
    a=Assembly(1.)
    rim,nonseam=spatial_masks(a)
    old=sorted(old6)
    new=sorted(set(range(20))-set(old))
    A=1/np.sqrt(6)
    correction=2*(2*D[old[0],20]-1)/(16*A)+D[old[0],20]*2/(16*A)
    print('seam area derivative per rim point',correction)
    for name,(s,val,p) in zip('ABC',caps()):
        l=a.sq.copy();l[a.rad]=s
        _,g,_=a.calc(l)
        du=np.zeros(51)
        for k,(i,j) in enumerate(a.keys):
            if j<50:
                du[i]+=l[k]*g[k]
                du[j]+=l[k]*g[k]
        pred=(p*D).sum(axis=1)
        assert np.ptp(pred[:20])<1e-12
        assert np.allclose(du[old],pred[0]-correction-.25)
        assert np.allclose(du[new],pred[0]+.25)
        struts=np.array([g[a.ids[i,2000+i]] for i in range(20)])
        assert np.allclose(struts[old],-.25) and np.allclose(struts[new],.25)
        print(name,'original point derivative in cap',pred[0],'six rim',du[old].mean(),'14 new',du[new].mean(),'vertical old and new',struts[old].mean(),struts[new].mean())
if __name__=='__main__':probe()
