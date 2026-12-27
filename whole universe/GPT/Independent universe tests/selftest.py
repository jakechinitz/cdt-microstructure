from catalogue import *
from ensemble import analyze,mixing
from cone_clock import trial
from controls import test
def verify():
    z=json.load(open('fixture.json'))
    meta=z['states'];assert len(meta)==258
    rng=np.random.default_rng(739)
    # Reconstruct each class ID after an arbitrary relabelling. Check full
    # causality on all supplied representatives, independently of changed-face lists.
    classes=set()
    for v in meta:
        K=set(map(tuple,v['simplices']));T=set(map(tuple,v['timelike']))
        assert check(K,T)[0]=='ok'
        root,aut=key(K,T);assert aut==v['aut'] and root not in classes;classes.add(root)
        perm=list(map(int,rng.permutation(v['N0'])))
        relabel=lambda Q:{tuple(sorted(perm[i] for i in s)) for s in Q}
        assert key(relabel(K),relabel(T))==(root,aut)
    print('Replayed',len(classes),'classes and relabelled copies',flush=True)
    X=rng.normal(size=(4,1000))
    assert mixing(X)['rhat']<1.01
    X[1]+=4;assert mixing(X)['rhat']>1.1
    print('mix check passed')
    samples=[dict(**v,chain=i%2,step=i) for i,v in enumerate(meta[:15])]
    a=analyze(samples);assert len(a['sizes'])==3
    assert all(abs(v['mean_cdf'][-1])<=1.00001 for v in a['sizes'])
    json.dumps(a,allow_nan=False)
    print('batch smoke test passed')
    for k in ('S3','S4','S5','torus4','pinch','S3xS1','S2xS2'):
        z,_=test(k,0)
        assert (z['screen']=='compatible' and 3.6<=z['local_dimension']<=4.4)==(k=='S4')
    print('combined controls passed')
    for i in (0,9):
        v=meta[i];K=set(map(tuple,v['simplices']));T=set(map(tuple,v['timelike']))
        info,p=trial(K,T)
        assert info['valid'] and min(p['spatial_volume'])>0
    print('clock smoke test passed')
if __name__=='__main__':verify()
