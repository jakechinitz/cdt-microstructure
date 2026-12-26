"""Reconstruct through the classical evolution and four isometries.
The deterministic sequence of geometries is side information."""
from verify import *
def interval(g,i,z,sign):
    n=preset[i]
    a,b=times[i:i+2];h=(b-a)/n
    t=np.linspace(a,b,n+1)
    kicks=scale(t)*h;kicks[[0,-1]]*=.5
    drifts=h/scale(.5*(t[1:]+t[:-1]))**3
    if sign==-1:kicks=-kicks[::-1];drifts=-drifts[::-1]
    for j in range(n+1):
        advance(*z,g.adj,g.w,g.factor,kicks[j],drifts[j] if j<n else 0.,j<n)
def mass(g,z):return (z[0]+1j*z[1])*np.sqrt(g.vol)
def physical(g,v):return np.array([v.real,v.imag])/np.sqrt(g.vol)
def forward(gs,z,c):
    records=[];H=split_matrix()
    for i,g in enumerate(gs):
        if i:
            a=gs[i-1];v=mass(a,z)
            ia,ib,ch,owners=route_counts(a,g)
            buf=np.zeros((2,2*g.N,5),complex)
            buf[0,ib,0]=v[ia];buf[0,ch,0]=v[owners]@H.T
            ans=lattice(buf,g,c)
            z=physical(g,ans[0,:,0]);ans[0,:,0]=0.
            records.append(ans)
        interval(g,i,z,1)
    return z,records
def reverse(gs,z,records,c,clear):
    H=split_matrix()
    for i in range(4,-1,-1):
        g=gs[i];interval(g,i,z,-1)
        if i:
            a=gs[i-1]
            ans=np.zeros_like(records[i-1]) if clear else records[i-1].copy()
            ans[0,:,0]=mass(g,z)
            v=lattice(ans,g,c,True)[0,:,0]
            ia,ib,ch,owners=route_counts(a,g)
            x=np.empty(2*a.N,complex);x[ia]=v[ib];x[owners]=v[ch]@H
            z=physical(a,x)
    return z
def check(rule,c):
    n=7;op=Update(coeff())
    gs=[op(m,settings) for m in [np.zeros((n,)*3,bool)]+list(fronts(n,1201,rule))]
    k=np.array([1,-1,0])*2*np.pi/n
    w=np.linalg.norm(np.linalg.solve(F.T,k))*n/L
    phase=gs[0].pos@k
    q0=np.array([np.cos(phase),w*np.sin(phase)])
    final,records=forward(gs,q0.copy(),c)
    rows={}
    for clear in (False,True):
        z=reverse(gs,final.copy(),records,c,clear)
        error=np.linalg.norm(z-q0,axis=1)/np.linalg.norm(q0,axis=1)
        rows['blank' if clear else 'kept']=error.tolist()
        if not clear:assert max(error)<1.e-8
    return rows
if __name__=='__main__':
    c=np.array(json.loads((directory/'longer_20261226_134006_062298/coeff.json').read_text())['ideal'])
    preset[0]=83;o=out('rewind')
    for rule in ['threshold','seed']:
        rows=check(rule,c);save(o/(rule+'.json'),rows);print(rule,rows)
