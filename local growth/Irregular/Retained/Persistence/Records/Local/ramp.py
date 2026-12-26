from band import *
def profile():
    t=np.r_[A.sum(1),(B+.25).sum(1)]
    return (t-t.mean())/t.std()
def ramp(a,z,prep,m):
    old=a.mask.copy()
    b,y=begin(a,z,prep,m)
    ids=b.anchor[(m&~old).ravel(),None]+np.arange(27)
    ab=np.column_stack([ids,ids+b.N])
    one=y[:,ids[:,0]];two=y[:,ids[:,0]+b.N]
    y[:,ab]=.5*((one+two)[:,:,None]+(two-one)[:,:,None]*profile())
    return b,y
def use(c,C=160.,base=ramp):
    def move(a,z,prep,m):
        b,y=base(a,z,prep,m)
        return b,signal(b,y,c,C)
    return move
if __name__=='__main__':
    o=out('ramp')
    pulse.steps[0]=86
    run(o,45,'fixed',1207,.055,tail=False,inspect=bands)
    for i,spec in enumerate(sys.argv[1:]):
        d,e,order=spec.split(',')
        c=poly(int(d),float(e),order=int(order))
        save(o/f'coeff{i}.json',c.tolist())
        print(np.round(ch.chebval(np.cos([.03,.06,.1,.15,.2,.25,.3,.5]),c),4),flush=True)
        pulse.move=use(c)
        run(o,45,'threshold',1207,.055,tail=False,name='trial'+str(i),inspect=bands)
