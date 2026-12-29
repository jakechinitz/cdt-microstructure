"""Decompose T at the same vertices chosen by the original observable."""
from sheet_check import *
# In each layer use the maximizer of the original four-simplex count,
# ties resolved by first sorted vertex id.
s=src[:src.index('    assert np.all((h[y]')]+'''
    tags=[np.flatnonzero((home==j)&(deg==m[j]))[0] for j in range(D)]
    p=np.argmax(m)
    assert np.all(m==deg[tags])
    spatial=cnt[tags,np.arange(D)]
    assert np.all(spatial>0)
    def T(k):return np.log((k[(p-1)%D]+k[(p+1)%D])/(k[(p-2)%D]+k[(p+2)%D]))
    def P(k):return np.log(k[p]/((k[(p-1)%D]+k[(p+1)%D])/2))
    return [T(m),T(spatial),T(m)-T(spatial),P(m),P(spatial),P(m)-P(spatial),m[p],spatial[p],m[p]/spatial[p]]
'''
exec(s)
for start in ['even','hump']:
    base=prev/'production'/(start+'10')
    rows=[]
    for p in sorted(base.glob('block_*.json')):
        r=json.loads(p.read_text())
        if r['completed']<=66666:continue
        for sw,a in frames([base/r['dir']/('next_%07d.bin'%r['start'])]):
            i=sw-r['end']+r['completed']
            if i>66666:rows.append([i,*inspect_one(a)])
    X=np.array(rows)
    ref=np.loadtxt(home/(start+'_sheets.csv'),delimiter=',',skiprows=1)
    assert np.array_equal(X[:,0],ref[:,0]) and max(abs(X[:,1]-ref[:,8]))<1.e-9
    print(start,len(X),X.mean(0),[stat(X[:,j]) for j in [1,2,3]],flush=True)
    save(home/(start+'_same_point.csv'),('sweep,T4,T3same,Tmult,peak4,peak3same,peakmult,degree4,degree3same,ratio\n'+''.join(','.join(str(z) for z in row)+'\n' for row in rows)).encode())
