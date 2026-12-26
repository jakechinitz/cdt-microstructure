from support import *
from phase import phase
def core(n):
    g=gather(n)
    d,p,r,dx,a,b=labels(g)
    y,_=candidate(g);side=p>=0
    pi=g['pi'];V=g['V']
    v=y[pi];u=np.concatenate((np.zeros((len(pi),1,4),int),v[:,:4]),axis=1)
    defect=(np.ptp(u[:,j]-u[:,i]-v,axis=-1)>0).any(axis=1)
    S=(4*(y*y).sum(axis=1)-y.sum(axis=1)**2)/3
    F,k=phase(g,'new')
    out=dict(n=n,overrides=k,slot_defect=int(sum(defect)),metrics={})
    for label,s in [('slots',S),('fractional',F),('seed',resolve(g)[0])]:
        e,bad=check(g,s);assert not any(bad)
        assert max(abs(3*s[g['unit']>=0]-g['unit'][g['unit']>=0]))<1.e-7
        badspace=0;fullspace=0
        for h in np.array_split(pi,1+len(pi)//16000):
            ev=np.linalg.eigvalsh(gram(s[h],C))[:,0]
            badspace+=int((ev< -1e-8).sum())
            fullspace+=int((ev>1e-8).sum())
        X,T=stars(g,s,defect)
        out['metrics'][label]=dict(mins=e.tolist(),neg=badspace,rank4=fullspace,total=T[0],disjoint=T[4],touch=T[5])
        print(n,label,badspace,fullspace,T[0],T[4],T[5],flush=True)
    return out
if __name__=='__main__':
    with (here/datetime.now().strftime('compare_%Y%m%d_%H%M%S.jsonl')).open('x') as f:
        for n in map(int,sys.argv[1:]):print(json.dumps(core(n)),file=f,flush=True);gc.collect()
