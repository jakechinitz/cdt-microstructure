"""Check two-source broadcast on the split's common tree, and the actual
64-bit lane encodings. No spatial waveform used for this check."""
from audit import *
from wire import q28
def check_transfer():
    mat=blocks(63).toarray()
    roots=[0,27];owner=np.full(54,-1);depth=np.zeros(54,int)
    todo=roots[:];owner[roots]=[0,1];edges=[]
    for u in todo:
        for v in np.flatnonzero(mat[u]):
            if owner[v]==-1:
                todo.append(v);edges.append((u,v));owner[v]=owner[u];depth[v]=depth[u]+1
    assert len(todo)==54 and depth.max()==12
    # two preceding root rounds for offset + masks. Exchange four FP32
    # pairs per source alongside mask, offsets and start of the broadcast.
    for mask in range(64):
        a=blocks(mask).toarray()
        data=[set() for _ in range(54)]
        for k,v in enumerate(roots):
            data[v].update([0,1,2]+list(range(3+4*k,7+4*k)))
        for t in range(1,23):
            messages={}
            if t<=4:
                messages[0,27]=t+2;messages[27,0]=t+6
            for u,v in edges:
                j=t-depth[v]
                if 0<=j<11:
                    if owner[v] and j>=3:j=3+(j-3+4)%8
                    assert (u,v) not in messages
                    messages[u,v]=j
            for (u,v),j in messages.items():
                assert a[u,v] and j in data[u]
            for (u,v),j in messages.items():data[v].add(j)
        assert all(len(x)==11 for x in data)
    return len(todo),depth.max()
def check_packing():
    x=np.random.default_rng(26).normal(size=(4096,2)).astype(np.float32)
    y=np.array([[q28(v) for v in row] for row in x],np.float32)
    a=(y.view(np.uint32).astype(np.uint64)>>4)
    masks=np.arange(len(x),dtype=np.uint64)%64
    p=a[:,0]|(a[:,1]<<28)|(masks<<56)
    assert np.array_equal(masks,p>>56)
    for j in range(2):
        bits=((p>>(j*28))&((1<<28)-1))<<4
        assert np.array_equal(bits.astype(np.uint32).view(np.float32),y[:,j])
    coords=np.random.default_rng(1).integers(-524288,524288,size=(4096,3),dtype=np.int64)
    z=coords+524288
    p=z[:,0]|(z[:,1]<<20)|(z[:,2]<<40)|((masks.astype(np.int64)%2)<<60)
    for j in range(3):assert np.array_equal(((p>>(20*j))&1048575)-524288,coords[:,j])
    return len(x)
if __name__=='__main__':
    print(check(),check_transfer(),check_packing())
