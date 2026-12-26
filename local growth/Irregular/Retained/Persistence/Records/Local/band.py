from testpolar import *
from walk import begin,bands
from numpy.polynomial import chebyshev as ch
from scipy.optimize import linprog
def poly(d,edge,pow=1.,order=2):
    # minimax leakage beyond a selected stop angle, pinned DC and zero slope at x=1
    t=np.linspace(0,np.pi,12001)[1:]
    k=np.arange(d+1)
    A=np.cos(t[:,None]*k)
    s=(t>=edge)
    bound=(np.sin(.5*edge)/np.sin(.5*t[s]))**pow
    F=np.column_stack([A[s],-bound])
    Z=np.column_stack([A,np.zeros(len(t))])
    res=linprog(np.r_[np.zeros(d+1),1.],np.vstack([F,-F*np.r_[np.ones(d+1),-1],Z,-Z]),np.r_[np.zeros(2*s.sum()),np.ones(len(t)*2)],
        np.array([np.r_[(k/d)**(2*i),0] for i in range(order)]),[1.]+[0.]*(order-1),bounds=(None,None))
    assert res.success
    c=res.x[:-1]
    assert max(abs(ch.chebval(np.cos(t),c)))<1.000001
    return c
@njit(parallel=True)
def recur(x,y,r,adj,w,v,C,ck,first):
    for i in prange(len(v)):
        for channel in range(2):
            z=x[channel,i];f=0.
            for l in range(4):f+=w[i,l]*(x[channel,adj[i,l]]-z)
            a=z+f/(C*v[i])
            if not first:a=2*a-y[channel,i]
            r[channel,i]+=ck*a
            y[channel,i]=a
def signal(g,y,c,C=160.):
    a=y.copy();b=np.zeros_like(y);r=y*c[0]
    for j in range(1,len(c)):
        recur(a,b,r,g.adj,g.w,g.vol,C,c[j],j==1)
        a,b=b,a
    return r
def transfer(c):
    def move(a,z,prep,m):
        b,y=begin(a,z,prep,m)
        return b,signal(b,y,c)
    return move
if __name__=='__main__':
    o=out('explore')
    pulse.steps[0]=92
    for j,spec in enumerate(sys.argv[1:]):
        d,e=spec.split(',')
        c=poly(int(d),float(e))
        print('coeff',np.round(c,3),'response',ch.chebval(np.cos([.03,.06,.10,.2,.3,.4,.5]),c),flush=True)
        save(o/f'coeff{j}.json',c.tolist())
        pulse.move=transfer(c)
        run(o,45,'threshold',1207,.055,tail=False,name='trial'+str(j),inspect=bands)
