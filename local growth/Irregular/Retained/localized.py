"""Individual unit-input gain in the underlying linear transfer, and
direct replay through rounded messages for each worst column."""
from wire import *
def run(n,rule,seed):
    prep=Update(coeff());settings=(14,0,131072)
    a=prep(np.zeros((n,)*3,bool),settings)
    rows=[]
    for m in fronts(n,seed,rule):
        b=prep(m,settings)
        base=a.anchor[b.parent]+b.sub*a.mask.ravel()[b.parent]
        norms,l1,z,bias=impulse.columns(a.adj,a.pos,b.pos,np.r_[base,base+a.N],b.vol,n,4.)
        gain=np.sqrt(norms/a.vol);idx=gain.argmax()
        x=np.zeros((2,2*a.N));x[0,idx]=1.
        y=shift(x,receive(a.adj,a.pos,x,n,4.),a.pos,b.pos,a.anchor,a.mask.ravel(),b.parent,b.sub,n,a.N,b.N)
        exact=np.sqrt(b.vol@(y[0]**2)/a.vol[idx])
        assert abs(exact-gain[idx])<1e-4 and bias<1e-10
        d=dict(inputs=len(gain),peak=gain[idx],at=idx,packets=exact,p99=np.quantile(gain,.99),l1=l1,dc=bias)
        print(rule,d,flush=True);rows.append(d);a=b
    return rows
if __name__=='__main__':
    o=outdir('local')
    for r in ['threshold','seed']:save(o/(r+'.json'),run(15,r,1201))
