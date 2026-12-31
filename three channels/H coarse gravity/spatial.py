import dual as d
from contrast import *
@d.njit
def bfs(neigh,seeds):
 n=len(neigh);queue=np.empty(n,np.int32);dist=np.zeros(n,np.int32)
 total=0.;results=np.zeros(4)
 for i in seeds:
    dist[:]=-1;dist[i]=0;queue[0]=i;end=1
    for j in range(n):
        assert j<end
        v=queue[j];a=dist[v]
        for z in neigh[v]:
            if dist[z]<0:dist[z]=a+1;queue[end]=z;end+=1
        if a<=2:results[0]+=1
        if a<=4:results[1]+=1
        if a<=8:results[2]+=1
        results[3]+=a/n
 return results/len(seeds)
def spatial(r):
 t=r['t'];name=r['name'];_,I,k,sg=region(name)
 f=d.base/name
 raw=d.gzip.open(f/'snapshots'/('state_%d.json.gz'%(int((f/'start_sweep.txt').read_text())+t))).read()
 assert d.hashlib.sha256(raw).hexdigest()==r['sha']
 def decode(key,n):
    l=raw.index(b'{',raw.index(key));h=raw.index(b'}',l)+1
    return d.numbers(np.frombuffer(raw,'u1'),l,h,n)
 a=decode(b'"vtime"',2*sum(r['nv'])).reshape(-1,2);p=decode(b'"pent"',6*r['n4']).reshape(-1,6)
 v=d.remap(a[:,0],p[:,1:]);times=a[:,1][v]
 del raw,p
 # only tetrahedra on lower time boundary, one owner per spatial tetrahedron
 mask=(times==(times[:,0:1]+1)%80).sum(1)==1
 # the first vertex can be the future tip
 mask |= (times==(times[:,0:1]-1)%80).sum(1)==4
 v=v[mask];times=times[mask]
 layer=np.where((times==times[:,:1]).sum(1)==4,times[:,0],(times[:,0]-1)%80)
 tetra=np.sort(v[times==layer[:,None]].reshape(-1,4),axis=1)
 assert (np.bincount(layer)*2).tolist()==r['mass']
 out=np.zeros((80,4))
 for i in I:
    tt=tetra[layer==i].astype('i8');n=len(tt)
    key=np.stack([((tt[:,a]*65536+tt[:,b])*65536+tt[:,c]) for a,b,c in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]],axis=1).ravel()
    assert tt.max()<65536
    ix=np.argsort(key).reshape(-1,2);assert np.all(key[ix[:,0]]==key[ix[:,1]]) and np.all(np.diff(key[ix[:,0]])>0)
    near=np.empty(len(key),'i4');near[ix]=ix[:,::-1]//4
    origins=np.random.default_rng(t+1000000*i+names.index(name)).choice(n,128,replace=False)
    out[i]=bfs(near.reshape(-1,4),origins);out[i,3]/=n**(1/3)
 return dict(name=name,t=t,contrast=[on_arc(g,I,k,sg) for g in out.T],avg=out[I[k:k+8]].mean(0).tolist(),arc=out[I].tolist())
if __name__=='__main__':
 with open('spatial.jsonl','x')as fp:
    for r in map(json.loads,open('graphs.jsonl')):
        if r['t'] not in (120000,300000,400000,580000):continue
        x=spatial(r);print(json.dumps(x),file=fp,flush=True);print(x['name'],x['t'],np.round(x['contrast'],4),flush=True)
