from shift import *
def pairing(g):
    d,p,r,dx,a,b=labels(g)
    y,_=candidate(g)
    side=p>=0
    mixed=side[a]!=side[b]
    fixed=g['unit']>=0
    assert not any(~fixed&~mixed)
    assert np.array_equal((4*(y*y).sum(axis=1)-y.sum(axis=1)**2)[fixed],g['unit'][fixed])
    assert max(g['T'][mixed])<=7
    tt=g['tt'];v=g['V'];pi=g['pi']
    # Orientation in the unwrapped old labels with slots separated by half steps.
    Z=dx[pi[:,:4]]*2+r[v[:,1:]]-r[v[:,0,None]]
    orient=np.sign(np.linalg.det(Z)).astype(int)
    assert min(abs(orient))==1
    # < dY cup dX1 cup dX2, fundamental chain >. First triangle is 012.
    # Y is the family 0 minus family 3 component.
    tri=pi[:,[0,4,1]]
    mul=orient*dx[pi[:,7],1]*dx[pi[:,9],2]
    cut=(side[v[:,0]]!=side[v[:,2]])
    Y=y[:,0]-y[:,3]
    curl=Y[tri]@np.array([1,1,-1])
    assert not any(curl[~cut])
    total=int(mul@curl)
    # Combine all occurrences of the same triangle for the sharp Cauchy denominator.
    f=v[cut,:3];nv=len(tt)
    key=(f[:,0]*nv+f[:,1])*nv+f[:,2]
    _,first,inv=np.unique(key,return_index=True,return_inverse=True)
    coeff=np.bincount(inv.ravel(),mul[cut]).astype(int)
    active=coeff!=0;K=int(coeff@coeff)
    # all interior mixed edge coefficients cancel in the boundary pairing
    signed=np.zeros(len(y),dtype=int)
    np.add.at(signed,tri,mul[:,None]*np.array([1,1,-1]))
    assert not np.any(signed[mixed])
    assert np.all(fixed[signed!=0])
    low=(signed!=0)&(tt[b]<=3)
    high=(signed!=0)&(tt[a]>=g['L'])
    assert np.all((signed==0)|low|high)
    lo=int(signed[low]@Y[low]);hi=int(signed[high]@Y[high])
    n=g['n']
    print('boundary',lo,hi,total,flush=True)
    assert abs(lo)==2*n**3 and abs(hi)==2*(n+1)*n*n and abs(total)==2*n*n
    assert int(coeff@curl[cut][first])==total
    stats=dict(n=n,total=total,past=lo,future=hi,triangles=int(active.sum()),denominator=K,
        lower_bound=4*n**4/K,mixed=int(mixed.sum()),unresolved=int(sum(~fixed)),max_ticks=int(max(g['T'][mixed])),
        max_coeff=int(abs(coeff).max()),coeff_hist=Counter(abs(coeff[active]).tolist()),
        slot_sq=int(curl[cut][first][active]@curl[cut][first][active]))
    return stats
if __name__=='__main__':
    with (here/datetime.now().strftime('flux_%Y%m%d_%H%M%S.jsonl')).open('x') as f:
        for n in map(int,sys.argv[1:]):
            z=pairing(gather(n));print(z,flush=True);print(json.dumps(z),file=f,flush=True);gc.collect()
