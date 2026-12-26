from spectrum import *
import spike
def check():
    n=17;op=Update(coeff());rng=np.random.default_rng(121)
    info=[]
    for m in [np.zeros((n,)*3,bool),*fronts(n,1201,'threshold')]:
        g=op(m,settings)
        z=rng.normal(size=(2,len(g.vol)))
        const=np.ones_like(z)
        assert np.array_equal(correct(g,const,(2/3,)*4),const)
        y=correct(g,z,(2/3,)*4)
        err=np.max(abs((y-z)@g.vol))/np.sum(np.abs(z)@g.vol)
        assert err<1.e-12
        d=dict(err=err,retained_power=(y**2@g.vol).sum()/(z**2@g.vol).sum())
        d['spectrum']=bands(g,z)
        info.append(d)
    return info
if __name__=='__main__':
    o=out('checks')
    save(o/'checks.json',check())
    pulse.steps[0]=92
    spike.move=four
    for r in ['threshold','seed']:
        for at in (1,3,4):spike.probe(o,r,at)
        spike.probe(o,r,4,'p')
