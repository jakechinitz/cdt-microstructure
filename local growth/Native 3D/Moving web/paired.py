"""Conditional, exactly invertible edge-rate transfer at fixed nodal geometry.
The two baseline fits depend on the retained vertex field. Each edge rate has
one residual coordinate which translates between fits. A change to the vertex
field is outside this construction."""
from holdout import *
from testframe import folder

def trial(z,center,r=2):
    a=assemble(r,z,center,False)
    b=assemble(r,z,center,True)
    # A shared edge keeps its identity. The only inner diagonal inherits the
    # disappearing diagonal's slot. No archived output enters the inverse.
    left={tuple(e):i for i,e in enumerate(a['edges'])}
    right={tuple(e):i for i,e in enumerate(b['edges'])}
    missing,=left.keys()-right.keys()
    added,=right.keys()-left.keys()
    perm=np.array([left[missing if t==added else t] for t in right])
    check(np.array_equal(np.sort(perm),np.arange(len(perm))),'inner pairing')
    check(np.array_equal(b['bdy'],a['bdy'][perm]),'boundary moved')
    def reference():
        return adjust(a,b,a['energy'](a['p']),a['M']@a['p'])[0]
    fwd=reference()
    shift=fwd-a['p'][perm]
    # New test probes off the reference section. This is an affine map in p.
    rng=np.random.default_rng(708)
    results=[]
    for strength in (0.,.001,.01):
        x=a['p']+strength*a['q']*rng.normal(size=len(perm))*(~a['bdy'])
        y=x[perm]+shift
        back=np.empty_like(x)
        back[perm]=y-(reference()-a['p'][perm])
        scale=a['vol']
        e=(b['energy'](y)-a['energy'](x))/scale
        m=(b['M']@y-a['M']@x)/scale
        results.append(dict(perturbation=strength,error=max(abs(e).max(),abs(m).max()),
             energy=abs(e).max(),momentum=abs(m).max(),inverse=abs(back-x).max(),
             unchanged=bool(np.array_equal(x[a['bdy']],y[b['bdy']]))))
    return dict(center=center,results=results)
if __name__=='__main__':
    out=folder/('paired_'+datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    out.mkdir()
    print(out,flush=True)
    # t=2 and t=4 are genuinely distorted. These are snapshots of the
    # moving-coordinate control and v is twice the extrinsic rate.
    for j in (0,5,10):
        z=np.load(folder/'testframe_20261225_220148_283049'/f'n21_s4_j{j}.npy')[:2]
        cases=[]
        for c in centers:
            x=trial(sample(z,24),list(c))
            cases.append(x)
            print(j,c,[r['error'] for r in x['results']],flush=True)
        write(out/f'j{j}.json',cases)
