from shift import *
def phase(g,kind):
    d,p,r,dx,a,b=labels(g)
    y,mask=candidate(g)
    m=(p[a]<0)&(p[b]>=0)
    n=g['n']
    post=d[b]+(d[b]>0)+r[b]
    w=y.astype(float)
    if kind=='new':w[m]-=d[b[m]]/n
    if kind=='old':w[m]-=post[m]/(n+1)
    if kind=='mean':w[m]=(w[m]-post[m]/(n+1))*math.sqrt((n+1)/n)
    s=(4*(w*w).sum(axis=1)-w.sum(axis=1)**2)/3
    fixed=g['unit']>=0
    bad=np.flatnonzero(fixed&(abs(3*s-g['unit'])>1.e-8))
    s[fixed]=g['unit'][fixed]/3
    return s,len(bad)
def test(g):
    for k in ('new','old','mean'):
        s,b=phase(g,k)
        e,h=check(g,s)
        print(g['n'],k,'overrides',b,e,h,end=' ',flush=True)
        if not h.any():
            r=score(g,s);print(r['raw'],r['bent'],flush=True)
        else:print()
if __name__=='__main__':
    for n in map(int,sys.argv[1:]):test(gather(n));gc.collect()
