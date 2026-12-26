"""Independent diagnostic. Put the saved rule's piecewise integer scale on a finer, non-rewiring wave grid."""
from moving import *
def test(m,k0,n,sub,ref):
    assert n%m==0
    d,k=run(m,k0,T=.5)
    ids=np.indices((n,)*3).reshape(3,-1).T
    x=(ids+.5)/n
    region=(ids//(n//m)).T
    q,p=start(x).reshape((2,n,n,n))
    H=.01/sub
    rows=[]
    for i in range(51):
        a=k[i][tuple(region)].reshape(q.shape)/k0
        if i%25==0:
            y=map_coordinates(ref[i//25,2],x.T*ref.shape[-1],order=3,mode='grid-wrap').reshape(q.shape)
            rows.append(dict(t=i/100,error=np.sqrt(np.sum(a**3*(q-y)**2)/np.sum(a**3*y*y))))
        if i==50:break
        la=lap(a)
        for s in range(sub):
            p-=.25*H*(lap(a*q)+a*lap(q)-q*la)
            q+=H*p/a**3
            p-=.25*H*(lap(a*q)+a*lap(q)-q*la)
    return rows
if __name__=='__main__':
    ref=np.load(spec)['ref']
    o=dest('stairs')
    for m,k0,n,sub in [(4,7,32,1),(4,7,48,2),(4,3,32,1),(4,32,32,1),(8,7,32,1),(8,32,32,1),(12,32,48,2)]:
        d=test(m,k0,n,sub,ref)
        print(m,k0,n,d,flush=True);save(o/f'm{m}k{k0}n{n}.json',d)
