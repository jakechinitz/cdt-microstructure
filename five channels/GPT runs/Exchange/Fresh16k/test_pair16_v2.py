from pair16_v2 import *
def test():
    k=d.CP[2]
    z=np.broadcast_to([16000.,12160.],(5000,2,2)).copy()
    a=report(z,k,15000,None)
    b=report(z,k,20000,a)
    assert decision(k,15000,a)[0]=='wait' and decision(k,20000,b)==('freeze',k)
    assert not report(z,k+.0001,20000,a)['ready'] and not report(z,k,25000,a)['ready']
    for i in range(2):
        v=z.copy();v[:,i,0]-=14
        c=report(v,k,20000,a)
        assert not c['ready'] and decision(k,20000,c)==('adjust',k-.001)
        v=z.copy();v[:,i,1]+=40
        c=report(v,k,20000,a)
        assert c['here'] and not c['ready']
        v[:2500,i,1]-=80
        c=report(v,k,20000,a)
        assert not c['here'] and decision(k,20000,c)[0]=='wait'
        assert decision(k,80000,report(v,k,80000,c))[0]=='hold'
    json.dumps([a,b,c])
    print('PASS missing block, changed k4, volume error, within and between drift, hold and freeze')
    m,X=setup();check_slots()
    for i,x in enumerate(X):
        y=d.load_start(base/m[i]['file'])
        rng='';ref=''
        for k1 in (k,k+.0001):
            seed=911919+i
            rng,series,stats=run4(x,k1,seed,rng)
            ref,st=y.step(cp(k1),4*STEPS,seed,ref)
            assert rng==ref and np.array_equal(stats,st) and x['m']==y.info()
            assert all(np.array_equal(u,v) for u,v in zip(x['g'].pack(),y.pack()))
            x['g'].audit();y.audit()
        print('PASS 2 x 4 sweeps exact random states, move statistics and geometry',i)
if __name__=='__main__':test()
