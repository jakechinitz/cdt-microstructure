"""After the reader writes anonymous responses, check actual retained diagonals and labels."""
import hashlib,json,sys,os
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1'
work=Path(__file__).resolve().parent
sys.path.insert(0,str(work.parent))
from spherical import guard,np,put
def check(a):
    key=json.loads((a/'key.json').read_bytes())
    d=np.array(key['disks']);A,B,C,D=d.T
    with np.load(a/'markers.npz') as m:
        x=m['x'];t=m['t'];peak=m['peak']
        assert not np.any(m['mask'][d])
    assert len(set(d.ravel()))==d.size
    s=x[A,:2]-x[B,:2];h=x[C,:2]-x[D,:2]
    proj=dict(plus=np.diag([1.,-1.]),cross=np.array([[0.,1.],[1.,0.]]),trace=np.eye(2))
    n=len(t); da=A*n+B;db=C*n+D
    rnd=np.random.default_rng(key['s']+15430).choice([-1,1],len(A))
    r=[]
    for j,(phase,drive,sg) in enumerate(key['labels']):
        path=a/f'v{j:02}.npz'
        with np.load(path) as z:v=z['v']
        # Scan the actual 4D piece list, independent of stored source orders.
        pick=np.zeros(n,dtype=bool);pick[d]=True
        subset=v[pick[v].sum(1)>=2]
        index=np.full(n,-1);index[d]=np.arange(d.size).reshape(d.shape)
        M=np.zeros((d.size,d.size),bool)
        for l in range(1,5):
            for k in range(l):
                v0=index[subset[:,k]];v1=index[subset[:,l]]
                ok=(v0>=0)&(v1>=0)
                M[v0[ok],v1[ok]]=True
        M=M|M.T
        seen=np.array([M[index[A],index[B]],M[index[C],index[D]]])
        assert np.all(seen[0]^seen[1])
        q=np.cos(2*np.pi*((t[A]-peak+20)%40-20)/6)
        if phase=='space':q*=np.cos(x[d,2].mean(1))
        if drive=='sham':q*=rnd
        else:
            M=proj[drive]
            q*=((s@M)*s-(h@M)*h).sum(1)
        assert np.all((np.where(seen[0],1,-1)*q*(-sg))>=-1e-13)
        r.append([j,int(sum(seen[0])),int(sum(seen[1])),int(sum(abs(q)<1e-13))])
    return r
if __name__=='__main__':
    job=guard.limit()
    out={}
    for a in sorted(work.glob('copy_*')):
        if (a/'anonymous.json').exists():
            guard.gate()
            dest=a/'edge_check.json'
            if not dest.exists():put(dest,check(a))
            R=np.array(json.loads(dest.read_bytes()))
            print(a.name,R[:,1:3].sum(),R[:,3].sum(),flush=True)
