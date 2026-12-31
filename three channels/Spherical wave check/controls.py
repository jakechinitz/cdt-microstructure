from spherical import *
def validate():
    r=np.random.default_rng(7723)
    x,T=unit600()
    X,E,datum=chart(T)
    assert np.max(abs(x@x.T-X@X.T))<1e-10
    geo=topology(X,T,E)
    assert geo['chart_ok'] and datum['split']<1+1e-10
    stats,H,A,R=response(X,E,True)
    s=stats['response']
    assert s[-1]>.1 and s[0]/s[-1]<1+1e-6
    readout=np.linalg.pinv(R)
    leak=max(np.abs(readout@A).max(),np.abs(readout@np.ones(len(E))).max())
    assert leak<1e-7 and np.allclose(readout@H,np.eye(10))
    left,right=X[E[:,0]],X[E[:,1]]
    c=dot(left,right);theta=np.arccos(c)
    u=unit(right-c[:,None]*left)
    amp=r.normal(size=(2,5))
    M=amp@Q.reshape(5,-1);M=M.reshape(2,3,3)
    # Independently integrate strain along the round geodesic before differencing.
    def measure(eps):
        length=np.zeros(len(E))
        for t in (np.arange(12)+.5)/12:
            a=(theta*t)[:,None]
            x=left*np.cos(a)+u*np.sin(a)
            v=-left*np.sin(a)+u*np.cos(a)
            g=np.zeros(len(E))
            for k in range(2):
                z=np.stack([dot(x@j.T,v) for j in J[k]],axis=1)
                g+=dot(z@M[k],z)
            length+=theta/12*np.sqrt(1+2*eps*g)
        return np.log(2*np.sin(length/2))
    eps=1e-6
    planted=(measure(eps)-measure(-eps))/(2*eps)
    signal_error=max(abs(readout@planted-amp.ravel()))
    assert signal_error<1e-7
    # finite coordinate shifts, exact normalized vertices
    y=r.normal(size=X.shape);delta=y-dot(y,X)[:,None]*X
    def displaced(e):
        q=unit(X+e*delta)
        return np.log(np.linalg.norm(q[E[:,0]]-q[E[:,1]],axis=1))
    shift_error=np.max(abs(readout@((displaced(eps)-displaced(-eps))/(2*eps))))
    assert shift_error<1e-7
    rot=np.linalg.qr(r.normal(size=(4,4)))[0]
    if np.linalg.det(rot)>0:rot[:,0]*=-1
    reflected=response(X@rot,E)
    assert np.max(abs(s-reflected['response']))<1e-7
    pairs=np.stack([np.arange(len(X))]*2,axis=1)
    linked=transport(X,X@rot,pairs,12)
    scramble=transport(X,r.permutation(X),pairs,12)
    assert linked['transport_ok'] and not scramble['transport_ok']
    Z,G,_=chart(np.array(list(itertools.combinations(range(5),4))))
    bare=response(Z,G)
    assert bare['response'][0]<1e-8 and bare['left']==0
    return dict(round=datum,geometry=geo,stats=stats,leakage=leak,rotation_error=shift_error,planted_error=signal_error,
        reflected=reflected['response'],positive=linked,negative=scramble,minimal=bare)
if __name__=='__main__':
    job=guard.limit()
    result=validate()
    print(result)
    put(here/'controls.json',result)
