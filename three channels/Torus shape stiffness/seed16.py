"""Static simplicial product and integrity checks only. No sampler steps."""
import os,sys,json,hashlib,itertools
from pathlib import Path
for k in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[k]='1'
import psutil
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'R3 collective moves'))
import fast
import numpy as np
sizes=[(5,5,6),(4,5,8)]
seeds=[31681017,31681039]
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def make(i):
    # Freudenthal torus followed by a single 2->3 and 33 or 13
    # stellar subdivisions, giving 1,000 spatial tetrahedra per layer.
    size=sizes[i];rng=np.random.default_rng(seeds[i])
    I=np.eye(3,dtype=int)
    def idx(v):return int(np.ravel_multi_index(tuple(np.asarray(v)%size),size))
    T=[]
    for p in np.ndindex(*size):
        for r in itertools.permutations(range(3)):
            T.append(tuple(sorted([idx(p)]+[idx(np.array(p)+d) for d in I[list(r)].cumsum(0)])))
    allE={e for r in T for e in itertools.combinations(r,2)}
    face={};pairs=[]
    for j,v in enumerate(T):
        for a in v:
            f=tuple(x for x in v if x!=a)
            if f in face:
                u,b=face.pop(f)
                if tuple(sorted((a,b))) not in allE:pairs.append((u,j,a,b,f))
            else:face[f]=(j,a)
    assert not face
    u,j,a,b,f=pairs[int(rng.integers(len(pairs)))]
    T=[v for k,v in enumerate(T) if k not in (u,j)]+[tuple(sorted((a,b,*e))) for e in itertools.combinations(f,2)]
    n=int(np.prod(size))
    while len(T)<1000:
        x=T.pop(int(rng.integers(len(T))))
        T.extend(tuple((*z,n)) for z in itertools.combinations(x,3));n+=1
    assert len(set(T))==len(T)==1000
    order=rng.permutation(n)
    T=sorted(tuple(sorted(int(order[v]) for v in tet)) for tet in T)
    a=np.array([(k+10**12,k//n) for k in range(8*n)],'i8')
    P=np.full((32000,11),-1,'i8')
    slots={};p=0
    for t in range(8):
        for tet in T:
            for cut in range(4):
                v=tuple(sorted([t*n+j for j in tet[:cut+1]]+[((t+1)%8)*n+j for j in tet[cut:]]))
                P[p,:6]=(p,*v)
                for h in range(5):
                    f=v[:h]+v[h+1:]
                    if f in slots:
                        j,l=slots.pop(f);P[j,l+6]=p;P[p,h+6]=j
                    else:slots[f]=(p,h)
                p+=1
    assert not slots and p==len(P)
    return np.array([8,10**12+len(a),p,len(a),p],'i8'),a,P
def inspect(i):
    data=make(i)
    for engine in [fast.ref.Geometry,fast.Fast]:
        a=engine(data);a.audit()
        assert all(np.array_equal(u,v) for u,v in zip(data,a.pack()))
        m=a.info()
        assert m['N41']==16000 and m['N32']==16000 and m['V']==[2000]*8
        del a
    return dict(i=i,sizes=list(sizes[i]),seed=seeds[i],N0=m['N0'],N41=m['N41'],N32=m['N32'],sha=[hashlib.sha256(x.tobytes()).hexdigest() for x in data])
if __name__=='__main__':
    psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
    rows=[inspect(i) for i in range(2)]
    print([(r['sizes'],r['N0'],r['N41'],r['N32']) for r in rows])
    f=here/'STATIC.json';b=(json.dumps(rows,indent=1)+'\n').encode()
    if f.exists():assert f.read_bytes()==b
    else:
        with f.open('xb') as stream:stream.write(b)
