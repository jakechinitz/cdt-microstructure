"""Long open history at fixed mean volume in expectation. No hard volume window here."""
from rerun import *
from scipy.optimize import brentq
def solve(R,L,action):
    data=[(v,v,1,v**3,0.) for v in widths]
    for a in R:
        x=a['rules'][0]
        W=a['logcount']+action*x['A']
        for n,m in ((a['n'],a['m']),(a['m'],a['n'])):
            data.append((n,m,L,x['V']+(L-34)*a['m']**3,W))
    a,b,t,v,w=np.array(data).T
    i=a.astype(int)-4;j=b.astype(int)-4
    def rate(h):
        c=w+h*(v-125*t)
        def eig(p):
            T=np.zeros((3,3));e=np.exp(c-p*t)
            np.add.at(T,(i,j),e)
            s,U=np.linalg.eigh(T)
            return s[-1],U[:,-1],e
        q=max(c/t)
        p=brentq(lambda y:eig(y)[0]-1,q-1.e-8,q+5,xtol=1.e-14)
        val,u,e=eig(p)
        f=u[i]*u[j]*e
        assert abs(f.sum()-1)<1.e-8 and min(f)>0
        return (f@v)/(f@t),f[(a==4)&(b!=4)].sum()/(f@t)
    h=brentq(lambda x:rate(x)[0]-125,-.01,.01,xtol=1e-14)
    vol,r=rate(h)
    assert abs(vol-125)<1e-7
    return dict(packet=L,action=action,volume=vol,tilt=h,per1000=r*1000,spacing=1/r)
if __name__=='__main__':
    rows=[]
    for rule in ['claude','bounded','boundedMin','near']:
        for L,action in product([30,34,38,42],[0,1]):
            z=solve(tableset(rule),L,action);z['rule']=rule;rows.append(z)
            if L==34:print(rule,action,round(z['per1000'],3),round(z['spacing'],2))
    csvout(folder/datetime.now().strftime('rates_%Y%m%d_%H%M%S.csv'),rows)
