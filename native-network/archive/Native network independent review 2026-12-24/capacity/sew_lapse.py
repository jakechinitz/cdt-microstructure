"""Independent strut variation on all physical cage points before/after.
A strut is the edge joining corresponding points on consecutive slices."""
from sew_spacetime import *
from point_test import point
def check():
    f=flat(3);w=insert(f,f[0])
    # Identify output vertices by the ordering used for the explicit 4-complex.
    v,q,_,_=point(w)
    pv=quotient(pocket())[0]
    points=sorted({pv((c,i)) for c in range(10) for i in range(10)})
    vid={v((c+54,i)):j for j,(c,i) in enumerate(points)}
    for c in range(54):
        for i in range(10):
            z=v((c,i))
            if z not in vid:vid[z]=100+len(vid)
    s=caps()[1][0]
    for H in [.5,1.,1.5]:
        a=Assembly(H)
        l=a.sq.copy();l[a.rad]=s
        _,g,_=a.calc(l)
        errs=[];old=[];out=[]
        for z,j in vid.items():
            k=a.ids[j,2000+j]
            out.append(2*H*g[k])
            errs.append(abs(out[-1]-q[z]/2))
            if j>=20 or j in old6:
                old.append(2*H*g[a.ids[j,1000+j]])
        assert len(old)==54 and len(out)==68 and max(abs(np.array(old)))<1e-12 and max(errs)<1e-12
        print('height',H,'incoming strut max absolute',max(abs(np.array(old))),
              'outgoing derivatives',Counter(map(float,np.round(out,8))),'max discrepancy from q/2',max(errs))
        if H==1:
            for j in [old6[0],next(k for k in range(20) if k not in old6)]:
                k=a.ids[j,2000+j]
                eps=1e-5
                L=l.copy();L[k]=(H+eps)**2
                M=l.copy();M[k]=(H-eps)**2
                fd=(a.calc(L)[0]-a.calc(M)[0])/(2*eps)
                print('independent finite difference',j,fd,'gradient',2*H*g[k])
                assert abs(fd-2*H*g[k])<1e-6
if __name__=='__main__':check()
