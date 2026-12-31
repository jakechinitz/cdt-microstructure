import dual as D
import numpy as np,json,sys,time
from numba import njit
from scipy.special import gammaln
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import breadth_first_order
from pathlib import Path
# Use the original loader and geometry checks until the start of the direct recurrence.
loader=Path('dual.py').read_text().split('def probe(name,t):')[1].split(' initial=x[neck].copy()')[0]
exec('def load_graph(name,t):'+loader+' return n,x,layer,neck,mass,sha',D.__dict__)
@njit
def moments(n,orig,lay,nsteps):
 x=orig.copy();y=orig.copy()
 out=np.zeros((nsteps,80))
 for j in range(nsteps):
    for i in range(len(n)):
        z=lay[i]
        if z>=0:out[j,z]+=x[i,0]*orig[i,0]+x[i,1]*orig[i,1]
    for i in range(len(n)):
        q=n[i];u=x[q[0],0];v=x[q[0],1]
        for k in range(1,5):u+=x[q[k],0];v+=x[q[k],1]
        if j==0:y[i,0]=.2*u;y[i,1]=.2*v
        else:y[i,0]=.4*u-y[i,0];y[i,1]=.4*v-y[i,1]
    y,x=x,y
 return out
def calc(name,t,ref):
 n,x,layer,neck,mass,sha=D.load_graph(name,t);assert sha==ref['sha']
 times=[4,16,64,256,1024,4096,16384]
 # cos(theta/2)^(2t) evaluated as a cosine series. Tail <= 2 exp(-J^2/t).
 N=1+int(np.ceil(np.sqrt(34*max(times))))
 # Reorder by distance from 0 for cache locality.
 graph=csr_matrix((np.ones(n.size,np.int8),n.ravel(),5*np.arange(len(n)+1,dtype='i4')),shape=(len(n),len(n)))
 idx=breadth_first_order(graph,0,return_predecessors=False);assert len(idx)==len(n)
 inverse=np.empty_like(idx);inverse[idx]=np.arange(len(n))
 lay=np.full(len(n),-1,dtype='i4');lay[neck]=layer
 y=moments(inverse[n[idx]],x[idx],lay[idx],N)/mass
 res={};diff=0
 for k in times:
    j=np.arange(min(k+1,N));a=np.exp(gammaln(2*k+1)-gammaln(k+1+j)-gammaln(k+1-j)-2*k*np.log(2))
    a[1:]*=2;a/=a.sum()
    v=2*(1-a@y[:len(a)])*(80/(2*np.pi))**2
    if str(k) in ref['ms']:diff=max(diff,float(np.max(abs(v-np.array(ref['ms'][str(k)])))))
    assert v.min()>0
    res[str(k)]=v.tolist()
 assert diff<1.e-6
 return dict(ref,ms=res,check=diff)
if __name__=='__main__':
 tic=time.time()
 with open(sys.argv[1],'x') as out:
    for name in sys.argv[2:]:
        for t in ([120000,300000] if name[0]=='C' else [400000,580000]):
            ref=next(x for x in map(json.loads,open('graphs.jsonl')) if x['name']==name and x['t']==t)
            z=calc(name,t,ref);print(json.dumps(z),file=out,flush=True)
            print(name,t,round(time.time()-tic,2),z['check'],flush=True)
