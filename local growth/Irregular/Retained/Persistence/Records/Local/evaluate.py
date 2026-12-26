from circuit import *
# Derivation and independent envelope check in limit.py.
preset=[84,150,153,157,10,196]
def propagate(g,z,i,mult=1,relaxed=False):
    t0,t1=times[i:i+2]
    count=preset[i]*mult
    h=(t1-t0)/count
    omega=np.sqrt(4*(g.n/L)**2*(8 if i==0 else 198))
    assert h*omega/scale(t0)<1.96
    line=np.linspace(t0,t1,count+1)
    a=scale(line);mid=scale((line[:-1]+line[1:])/2)
    t0row=sample(g,z,t0,h)
    samples=[t0row]
    # matched half kicks at observations. No extra force calls at the causal stages.
    # A synchronized momentum at an intermediate snapshot is computed in a scratch copy.
    every=max(1,count//(12 if i==5 else 4))
    for j in range(count+1):
        if j and j<count and j%every==0:
            p=z[1].copy()
            advance(z[0],p,g.adj,g.w,g.factor,h*a[j]/2,0.,False)
            samples.append(sample(g,(z[0],p),line[j],h))
            del p
        advance(*z,g.adj,g.w,g.factor,h*a[j]*(.5 if j in (0,count) else 1),h/mid[j]**3 if j<count else 0.,j<count)
    samples.append(sample(g,z,t1,h))
    assert np.isfinite(samples[-1]['H']) and samples[-1]['H']>0
    if i==5:
        drift=max(abs(r['shadow']/t0row['shadow']-1) for r in samples)
        assert drift<1e-8,drift
    return samples


def filter_choice(d,e,order,reg=0.):
    c=poly(d,e,order=order)
    if reg:c=c*(1-reg);c[0]+=reg
    b,v,h=factor(c)
    # use the actual coefficients realized by the rounded angles
    mid=h[0,d]
    a=np.r_[mid,h[0,d+1:]+h[0,:d][::-1]]
    return c,a
def go(o,tag,coefs,rule,seed=1207,sig=.055,n=45):
    pulse.propagate=propagate
    pulse.move=use(coefs)
    d=run(o,n,rule,seed,sig,tail=False,name=tag,inspect=bands)
    print('endpoint',tag,d['rows'][-1]['readings'][-1]['H'],flush=True)
if __name__=='__main__':
    o=out('sweep')
    go(o,'fixed',None,'fixed')
    for i,s in enumerate(sys.argv[1:]):
        d,e,k=s.split(',')
        c,a=filter_choice(int(d),float(e),int(k))
        print(np.round(ch.chebval(np.cos([.03,.06,.1,.15,.2,.25,.3,.5]),a),4),flush=True)
        save(o/f'c{i}.json',dict(ideal=c.tolist(),actual=a.tolist()))
        go(o,'case'+str(i),a,'threshold')
