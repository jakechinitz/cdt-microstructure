"""Upper envelope for |L| v / v over legal local masks."""
from testpolar import *
def envelope():
    p=np.exp(coeff())
    # rows of 64x54 fine cell types and two coarse types. Group options
    # by directed port. Each port takes the worst allowed neighbour type.
    edges=[]
    N=64*54
    def one(u,v,w):
        e=len(edges);edges.append([(u,v,w)])
    for m in range(64):
        a=6-m.bit_count()
        items=common.copy()
        for k in range(6):
            if not m>>k&1:items+=caps[k//2][k%2]
        for b,k,j in items:
            r=9*(p[a+6*(k!=0)] if a else 1.)
            one(54*m+27+b,54*m+j,r);one(54*m+j,54*m+27+b,r)
        for i,(port,plus,minus) in enumerate(cross):
            for k,(send,recv) in enumerate([([port]+plus,minus),(minus,[port]+plus)]):
                if m>>(2*i+k)&1:
                    for q,(b,d,j) in [(0,s) for s in send]+[(1,s) for s in recv]:
                        vals=[]
                        for t in range(64):
                            if not t>>(2*i+1-k)&1:continue
                            u=6-t.bit_count()
                            r=9*(p[24+a+u+10*(d!=0)] if a+u else 1.)
                            vals.append((54*m+(j if q else 27+b),54*t+(27+b if q else j),r))
                        edges.append(vals)
                elif k==0:one(54*m+27+port[0],N,27*p[18+a])
                else:one(54*m,N+1,27*p[12+a])
    one(N,N+1,1.);one(N+1,N,1.)
    for i,(port,_,_) in enumerate(cross):
        edges.append([(N,N+1,1.)]+[(N,54*m+27+port[0],p[18+6-m.bit_count()]) for m in range(64) if not m>>(2*i)&1])
        edges.append([(N+1,N,1.)]+[(N+1,54*m,p[12+6-m.bit_count()]) for m in range(64) if not m>>(2*i+1)&1])
    src=np.array([e[0][0] for e in edges]);assert np.all(np.bincount(src)==4)
    offs=np.cumsum([0]+[len(e) for e in edges[:-1]])
    u,v,w=map(np.array,zip(*(z for e in edges for z in e)))
    def rate(x):
        return np.bincount(src,np.maximum.reduceat(w*(x[u]+x[v]),offs))
    x=np.ones(N+2)
    for j in range(24):
        b=rate(x);x=np.maximum(b/b.max(),.01)
    y=rate(x)
    C=max(y/x)
    data=json.loads((home/'gravity_20261226_120159_986117'/'metric.json').read_text())
    steps=[int(np.ceil((j-i)*.01*45/L*np.sqrt(4*(8 if i==0 else C))/(1.96*data['scales'][i]))) for i,j in zip([0,35,53,75,103],[35,53,75,103,105])]
    return dict(C=C,steps=steps,force=sum(steps)+5,limit=(1050-sum(steps)-5)//4)
if __name__=='__main__':
    r=envelope();print(r);save(out('bound')/'rate.json',r)
