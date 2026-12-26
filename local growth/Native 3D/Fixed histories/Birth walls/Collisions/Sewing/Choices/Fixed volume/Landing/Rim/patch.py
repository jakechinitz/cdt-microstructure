from template import *
from scipy.optimize import least_squares
def setup():
    targ=target()
    forms=list(dict.fromkeys(f for k in targ for h,f in k[5]))
    q=np.array(forms)
    cnt=np.zeros((len(targ),len(q),10))
    for row,z in enumerate(targ):
        for h,f in z[5]:cnt[row,forms.index(f),h]+=1
    return np.array(list(targ.values())),q,cnt
def audit(q,cnt):
    e=gram(q)
    U=B@np.linalg.inv(e)@B.T
    a,b=opp.T
    angles=np.arccos(np.clip(-U[:,a,b]/np.sqrt(U[:,a,a]*U[:,b,b]),-1,1))
    deficit=2*np.pi-(cnt*angles).sum(axis=(1,2))
    x,y,z=q[:,TE].transpose(2,0,1)
    areas=np.sqrt(4*x*y-(x+y-z)**2)/36
    return deficit,(cnt*areas).sum(axis=(1,2))/cnt.sum(axis=(1,2))
def diagnostic():
    w,q,cnt=setup()
    print(len(q),np.unique(q),w.sum())
    for f,s in [(39.666667,119/3),(26.666667,80/3)]:q[q==f]=s
    X=[119/3,36.25,80/3]
    loc=np.stack([q==v for v in X])
    def replace(v):
        y=q.copy()
        for a,k in zip(v,loc):y[k]=a
        return y
    def run(v):
        y=replace(v);d,a=audit(y,cnt)
        print(v, 'A',w@(d*a),'bent',sum(abs(d)>1e-7),'max',abs(d).max(),'abs cost',w@(abs(d)*a),'eig',np.linalg.eigvalsh(gram(y)).min())
    run(X);run([36,34,28])
    r=least_squares(lambda v:audit(replace(v),cnt)[0],X,gtol=1e-13,ftol=1e-13,xtol=1.e-13)
    run(r.x)
if __name__=='__main__':diagnostic()
