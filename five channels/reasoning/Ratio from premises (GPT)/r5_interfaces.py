"""Numerical lower bound on rank of selected columns of the connected patch map.
No run or H engine data. Build a new subcode made from orthogonal paired states."""
from pathlib import Path
import sys,os,math,json
home=Path(__file__).resolve().parent
ref=home.parents[2]/'01 Current Papers/Microstructure CDT/replication/reference/workspace/Matter sector/chain_clock_2026-10-13'
sys.path.insert(0,str(ref/'causal_primitive_realization_2026-10-16'))
from cycle_patch import singlets,coherent,equal_area_normals,FACE_PAIRS,np
B=singlets((3,3,3,3))
metric=np.fliplr(np.diag([(-1)**(3-m) for m in range(-3,4)]))
bi=np.einsum('xy,kyjab->kxjab',metric,B)
pair=np.load(ref/'working_metric_prototype'/'block_map.npz')['normalized_fusion'].T.reshape(7,7,13)
assert np.linalg.norm(pair.reshape(49,13).conj().T@pair.reshape(49,13)-np.eye(13))<1e-10
def row(vec,pp,cols):
    mats=[np.einsum('kijab,a,b->kij',bi,vec[a],vec[b],optimize=True) for a,b in pp]
    blocks=[np.einsum('klu,kij,ljr->uir',pair,mats[i],mats[i+1],optimize=True) for i in range(0,len(pp),2)]
    q=blocks[0][cols[:,0]]
    for i,b in enumerate(blocks[1:-1],1): q=q@b[cols[:,i]]
    return np.einsum('vij,vji->v',q,blocks[-1][cols[:,-1]])
def test(name,pp,dim):
    rng=np.random.default_rng(271225)
    js=[3*sum(i in p for p in pp) for i in range(4)]
    assert all(a!=b for a,b in pp)
    assert min(js[0]+js[1],js[2]+js[3])-max(abs(js[0]-js[1]),abs(js[2]-js[3]))+1==dim
    k=len(pp)//2
    cols=np.array(np.unravel_index(rng.choice(13**k,min(4096,13**k),replace=False),(13,)*k)).T
    R=[]
    for j in range(dim*3+20):
        if js[0]==js[1]:ns=equal_area_normals(rng)
        else:
            # Sample closed normals to avoid projecting almost orthogonally to the invariant space.
            length=rng.uniform(12.02,17.98)
            phi=rng.uniform(-math.pi,math.pi)
            z=(length**2+9-225)/(6*length)
            a=math.sqrt(1-z*z)
            c=length/30
            b=math.sqrt(1-c*c)
            ns=np.array([[a,0,z],[-a/5,0,(length-3*z)/15],
                         [b*math.cos(phi),b*math.sin(phi),-c],[-b*math.cos(phi),-b*math.sin(phi),-c]])
            assert np.linalg.norm(js@ns)<1e-12 and np.max(abs(np.linalg.norm(ns,axis=1)-1))<1e-12
        z=row([coherent(3,n) for n in ns],pp,cols)
        R.append(z/np.linalg.norm(z))
    A=np.array(R);U,s,V=np.linalg.svd(A[:-16],full_matrices=False)
    F=V[:dim]
    err=np.max(np.linalg.norm(A[-16:]-(A[-16:]@F.conj().T)@F,axis=1))
    rank=int(sum(s>s[0]*1e-10))
    result=dict(name=name,cycle=pp,spins=js,dimension=dim,cols=len(cols),rank=rank,
        smallest_required=float(s[dim-1]/s[0]),next=float(s[dim]/s[0]),holdout=float(err))
    print(result,flush=True)
    return result
if __name__=='__main__':
 results=[test('r3 reference',FACE_PAIRS,19),
 test('31',[(0,1),(2,3),(1,2),(1,3),(2,3),(1,2),(2,3),(1,3)],7),
 test('22',FACE_PAIRS+[(1,2),(0,1),(0,3),(2,3)],31)]
 if all(r['rank']==r['dimension'] and r['holdout']<1e-8 for r in results):
    out=home/'interfaces.json';v=json.dumps(results,indent=1)
    if not out.exists():out.write_text(v)
