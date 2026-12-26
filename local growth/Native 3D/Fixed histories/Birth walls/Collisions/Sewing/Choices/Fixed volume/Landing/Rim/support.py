from flux import *
from sorter import get
def test(g):
    d,p,r,dx,a,b=labels(g)
    y,_=candidate(g);side=p>=0
    pi=g['pi'];V=g['V']
    v=y[pi];u=np.concatenate((np.zeros((len(pi),1,4),int),v[:,:4]),axis=1)
    defect=(np.ptp(u[:,j]-u[:,i]-v,axis=-1)>0).any(axis=1)
    s=resolve(g)[0]
    stars0,tot=stars(g,s,defect)
    # Check the projected boundary sum separately at each transverse residue.
    tri=pi[:,[0,4,1]]
    Z=dx[pi[:,:4]]*2+r[V[:,1:]]-r[V[:,0,None]]
    orient=np.sign(np.linalg.det(Z)).astype(int)
    mul=orient*dx[pi[:,7],1]*dx[pi[:,9],2]
    cut=(side[V[:,0]]!=side[V[:,2]])
    f=V[cut,:3];nv=len(g['tt'])
    key=(f[:,0]*nv+f[:,1])*nv+f[:,2]
    _,first,inv=np.unique(key,return_index=True,return_inverse=True)
    coeff=np.bincount(inv.ravel(),mul[cut]).astype(int)
    active=coeff!=0
    n=g['n'];trn=d[f[first,0],1]*n+d[f[first,0],2]
    out={}
    for name,w in [('slots',y),('fractional',y.astype(float).copy())]:
        if name=='fractional':
            m=~side[a]&side[b]
            w[m]-=d[b[m]]/n
            w[g['unit']>=0]=y[g['unit']>=0]
        h=w[:,0]-w[:,3]
        curl=(h[tri]@np.array([1,1,-1]))[cut][first]
        groups=np.bincount(trn,coeff*curl)
        out[name]=dict(l1=float(abs(curl[active]).sum()),l2sq=float(curl[active]@curl[active]),peak=float(abs(curl[active]).max()),groups=Counter(np.round(groups,7).tolist()))
    out['triangles_per_group']=Counter(np.bincount(trn[active]).tolist())
    out['terms']=[v for v in tot if v[0] in ('away','beside')]
    out['n']=n
    print(out,flush=True)
    return out
if __name__=='__main__':
    with (here/datetime.now().strftime('support_%Y%m%d_%H%M%S.jsonl')).open('x') as f:
        for n in map(int,sys.argv[1:]): print(json.dumps(test(gather(n))),file=f,flush=True);gc.collect()
