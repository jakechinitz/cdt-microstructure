from shift import *
def ranktest(g):
    y,_=candidate(g);sp=(4*(y*y).sum(axis=1)-y.sum(axis=1)**2)/3
    assert max(abs(sp[g['unit']>=0]*3-g['unit'][g['unit']>=0]))==0
    pi=g['pi'];d=y[pi]
    e,b=check(g,sp);assert not b.any()
    u=np.concatenate((np.zeros((len(pi),1,4),int),d[:,:4]),axis=1)
    diff=u[:,j]-u[:,i]-d
    mismatch=(np.ptp(diff,axis=-1)>0).any(axis=1)
    X=np.vstack([np.eye(3),-np.ones((1,3))])
    det=np.linalg.det(np.concatenate([d[:,:4]@X,g['T'][pi[:,:4],None]],axis=2))
    # old chart simplex orientation from slot coordinates
    p=np.array([x[0] for x in g['pts']]);r=np.array([x[1] for x in g['pts']])
    nv=np.column_stack([p[:,:3],(p[:,3]-p[:,:3].sum(axis=1))%g['n']])
    V=g['V'];a=V[:,0,None];h=V[:,1:]
    J=np.linalg.det(((nv[h]-nv[a])%g['n'])*2+r[h]-r[a])
    stats=score(g,sp)
    rows,tot=stars(g,sp)
    stats.update(mins=e.tolist(),mismatch=int(sum(mismatch)),counts=tot,det=Counter(np.rint(det*np.sign(J)).astype(int).tolist()),n=g['n'])
    print(g['n'],stats['raw'],stats['bent'],stats['mismatch'],stats['det'],[(k,c,round(v,4)) for k,c,v in tot[4:7]],flush=True)
    return stats,rows
if __name__=='__main__':
    out=here/datetime.now().strftime('single_%Y%m%d_%H%M%S');out.mkdir()
    for n in map(int,sys.argv[1:]):
        z,rows=ranktest(gather(n))
        with (out/f'n{n}.json').open('x') as f:json.dump(dict(stats=z,rows=[[*k,v] for k,v in rows.items()]),f)
        gc.collect()
