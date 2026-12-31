"""Post-hoc spatial cross-check on the same slices with no sampled origins."""
from spatial import *
from scipy.sparse import csr_matrix,eye
from scipy.sparse.linalg import eigsh
from threadpoolctl import threadpool_limits
def spectral(near):
 n=len(near);g=csr_matrix((np.full(n*4,.25),near.ravel(),np.arange(0,4*n+1,4)),shape=(n,n))
 assert (g-g.T).nnz==0
 vals,vec=eigsh(eye(n,format='csr')-g,k=3,which='SA',tol=1e-7,v0=np.random.default_rng(6543).normal(size=n))
 ix=np.argsort(vals);vals=vals[ix];vec=vec[:,ix]
 assert abs(vals[0])<1e-8 and vals[1]>0 and np.max(np.linalg.norm(vec-g@vec-vec*vals,axis=0))<1e-6
 return (1/np.sqrt(vals[1:]))/n**(1/3)
# Reuse the verified dual adjacency builder, now for only the eight selected layers.
import spatial as source
base=Path('spatial.py').read_text()
block=base[base.index('def spatial('):base.index('    origins=')]
block=block.replace('def spatial','def eigen').replace('np.zeros((80,4))','np.ones((80,2))').replace('for i in I:','for i in I[k:k+8]:')
exec(block+'''    out[i]=spectral(near.reshape(-1,4))
 parity=sg*(-1.)**np.arange(k,k+8)
 a=out[I[k:k+8]]
 return dict(name=name,t=t,scales=a.tolist(),contrast=(np.log(a).T@parity/8).tolist())
''',globals())
if __name__=='__main__':
 with threadpool_limits(limits=1),open('spectrum.jsonl','x')as f:
    for r in map(json.loads,open('graphs.jsonl')):
        if r['name'][0]!='H':continue
        ans=eigen(r);print(json.dumps(ans),file=f,flush=True);print(ans['name'],ans['t'],ans['contrast'],flush=True)
