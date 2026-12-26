"""Regroup the exact canonical codes and form the 40-site return matrix without a 50-site dense array."""
from pathlib import Path
import ast,struct,gzip,time
from collections import Counter
import numpy as np
from scipy.sparse import csr_matrix,diags,save_npz
here=Path(__file__).resolve().parent
root=here/'fifth_tables'
def earlier():
    d=np.load(here/'../Native network independent review 2026-12-24/capacity/screen11/energy/active/base.npz')
    aut=d['aut'].astype(np.int64)
    r=np.loadtxt(here/'native_edges.csv',delimiter=',',skiprows=1,dtype=int)
    ids=[np.array([0])];F=[];wt=[aut[:1]]
    for _ in range(2):
        i,j,f=r[(r[:,0]==1)&np.isin(r[:,1],ids[-1]),1:].T
        y=np.unique(j);F.append(csr_matrix((f,(np.searchsorted(y,j),np.searchsorted(ids[-1],i))),shape=(len(y),len(ids[-1]))))
        ids.append(y);wt.append(aut[y])
    i,j,f,a=np.loadtxt(here/'native_third.csv',skiprows=1,delimiter=',',dtype=int).T
    y=np.unique(j);ids.append(y);wt.append(np.load(here/'native_40.npz')['aut'].astype(np.int64))
    assert (wt[-1][j]==a).all()
    F.append(csr_matrix((f,(j,np.searchsorted(ids[2],i))),shape=(len(y),len(ids[2]))))
    return F,wt
def norm2(aut,h):
    return sum(int(x)*int(y)**2 for x,y in zip(aut,h))
def reduce():
    assert (root/'complete.txt').exists()
    F,wt=earlier()
    h=np.ones(1,dtype=np.int64);norms=[norm2(wt[0],h)]
    for k,m in enumerate(F):
        h=m@h;norms.append(norm2(wt[k+1],h))
    nr=len(h);G=csr_matrix((nr,nr),dtype=np.int64)
    orders=np.zeros(nr,dtype=np.int64);n50=0;count=Counter();mass=Counter();nz=0;targets=0
    for part in range(32):
        idx={};aut=[];src=[];dst=[];freq=[]
        with gzip.open(root/('%02d.gz'%part),'rb') as f:
            data=f.read()
        for i,a,u,k in struct.iter_unpack('<HHH400s',data):
            j=idx.setdefault(k,len(idx))
            if j==len(aut):aut.append(a)
            assert a==aut[j] and a*u%wt[-1][i]==0
            src.append(i);dst.append(j);freq.append(u)
        A=np.array(aut,dtype=np.int64)
        M=csr_matrix((np.array(freq,dtype=np.int64),(dst,src)),shape=(len(A),nr))
        assert M.nnz==len(src)
        orders+=M.T@np.ones(len(A),dtype=np.int64)
        hp=M@h
        n50+=norm2(A,hp)
        for u in np.unique(np.diff(M.indptr)):
            rows=np.diff(M.indptr)==u
            count[int(u)]+=int(sum(rows));mass[int(u)]+=norm2(A[rows],hp[rows])
        G=G+M.T@diags(A,dtype=np.int64,format='csr')@M
        nz+=M.nnz;targets+=len(A)
        np.savez_compressed(root/('links%02d.npz'%part),p=M.indptr,i=M.indices,f=M.data.astype(np.int16),a=A.astype(np.int16))
        del idx,data,src,dst,freq
        if part%8==7: print('buckets',part+1,'targets',targets,'edges',nz,flush=True)
    assert (nr,int(sum(orders)),nz)==ast.literal_eval((root/'complete.txt').read_text())
    assert n50==sum(int(x)*int(y) for x,y in zip(h,G@h))
    norms.append(n50);print('norms',norms,'parent number',sorted(count.items()),'mass',sorted(mass.items()),flush=True)
    G=G.tocsr()
    assert (G-G.T).nnz==0
    save_npz(root/'gram.npz',G)
    np.savez(root/'fifth.npz',orders=orders,h=h)
    print('ordered',int(sum(orders)),'span',orders.min(),orders.max(),'nnz Gram',G.nnz)
    for k,(a,b) in enumerate(zip(norms,norms[1:])):
        print(10*k+10,'->',10*k+20,'squared',b/a,'ratio',(b/a/480)**.5,'error',(b/a/(240*(k+1)*(k+2)))**.5-1)
    w=wt[-1]
    rev=G@h/np.sqrt(w)
    print('return lost',1-n50**2/(norms[-2]*(rev@rev)))
if __name__=='__main__':reduce()
