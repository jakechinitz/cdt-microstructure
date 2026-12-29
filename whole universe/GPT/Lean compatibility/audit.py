"""Read-only geometry and weight audit. Run from this folder with Python and NumPy."""
from pathlib import Path
from itertools import combinations
import csv,struct,math,sys,json
import numpy as np
root=Path('../../Free webs 2026-12-26/Whole universe')
ln=math.log(2);theta=math.acos(.25);beta=ln/(2*math.pi)
c=ln*(2-10*theta/(2*math.pi))
cosmo=.8+c
pairs=list(combinations(range(5),2))
tri=np.array(list(combinations(range(5),3)))
fac=np.array(list(combinations(range(5),4)))
trio=np.array([[pairs.index(ij) for ij in combinations(t,2)] for t in tri])
fedges=np.array([[pairs.index(ij) for ij in combinations(t,2)] for t in fac])
def keys(verts):
    return np.sort(verts.astype(np.int64),axis=-1)@(1<<(np.arange(verts.shape[-1])*15))
def independent(z):
    v=z[:,:5].astype(np.int64); lab=z[:,5:].astype(np.int32)
    assert v.min()>=0 and v.max()<32768 and abs(lab).max()<=1
    V=np.unique(v).size
    S=np.zeros_like(v)
    for j,(a,b) in enumerate(pairs):
        S[:,a]-=lab[:,j];S[:,b]+=lab[:,j]
    S=np.sign(S)
    for j,(a,b) in enumerate(pairs):
        assert np.array_equal(lab[:,j],np.where(S[:,a]*S[:,b]==-1,S[:,b],0))
    lo,hi=np.sort(np.stack([(S==-1).sum(1),(S==1).sum(1)]),axis=0)
    assert lo.min()>=1
    types=np.bincount(np.where(lo==1,hi-1,hi+2),minlength=6)
    A=keys(v[:,tri]);T=np.count_nonzero(lab[:,trio],axis=-1)
    # Group all ten triangle occurrences of each simplex by the three vertex IDs.
    t,idx,inv,deg=np.unique(A.ravel(),return_index=True,return_inverse=True,return_counts=True)
    cat=T.ravel()[idx];assert np.array_equal(cat[inv.ravel()],T.ravel())
    counts=np.bincount(cat,minlength=3)
    assert len(counts)==3 and sum(deg)==10*len(z)
    # Check all tetrahedral walls and spatial triangle owners directly.
    walls=v[:,fac];ids=keys(walls)
    assert (np.unique(ids,return_counts=True)[1]==2).all()
    space=walls[(lab[:,fedges]==0).all(2)]
    uw,rep,mult=np.unique(keys(space),return_index=True,return_counts=True)
    assert (mult==2).all()
    owner_keys=keys(space[rep][:,list(combinations(range(4),3))])
    owned,num=np.unique(owner_keys,return_counts=True)
    assert np.array_equal(owned,t[cat==0]) and (num==2).all()
    angle=beta*np.sum(2*math.pi-deg*theta)
    assert abs(angle-(math.log(4)*V+c*len(z)))<1.e-8
    return V,types,counts,angle
def audit(path,target,raw):
    def read(ext):
        data=list(csv.reader(path.with_suffix(ext).open()))
        rows={int(r[0]):r for r in data}
        assert len(rows)==len(data)
        return rows
    C=read('.csv');H=read('.geom');assert C.keys()==H.keys()
    result=[]
    for j,r in H.items():
        M,V=map(int,C[j][1:3]);counts=list(map(int,r[7:]))
        u,a,b,d,e,f,sl,t1,t2=counts
        assert u==0 and sum(counts[:6])==M==int(float(r[1]))
        assert sl==a+b+d and sl+t1+t2==2*(M+V)
        angle=ln*(sl+t1+t2)-10*beta*theta*M
        lw=angle-cosmo*M-.02*(M-target)**2
        assert abs(lw-float(r[2]))<1e-7 and abs(float(r[3]))<1e-8
        result.append((j,M,V,sl,d,b+a+e,abs(lw-float(r[2]))))
    checked=0
    if raw:
        with path.with_suffix('.bin').open('rb') as fb:
            while header:=fb.read(8):
                j,M=struct.unpack('<ii',header)
                z=np.frombuffer(fb.read(30*M),'<i2').reshape(M,15)
                n,types,counts,angle=independent(z)
                assert int(C[j][2])==n and int(C[j][1])==M
                assert list(types)+list(counts)==list(map(int,H[j][7:]))
                assert abs(angle-cosmo*M-.02*(M-target)**2-float(H[j][2]))<1e-7
                checked+=1
        assert checked==sum(j%200==0 for j in H)
    return result,checked
def main():
    groups={}
    for n in ['thin','spread','contactA','contactB']:
        groups['mixed',n,1024]=sorted((root/'Long mixed run/data').glob(n+'_*.geom'))
        groups['relocation',n,1024]=[Path('../Long relocation')/(json.loads(p.read_text())['stem']+'.geom') for p in sorted(Path('../Long relocation/data').glob(n+'_*.done'))]
    for n in ['even2048','hump2048','even4096','hump4096']:
        fs=sorted((root/'Bigger webs/data').glob(n+'_*.geom'))
        if fs:groups['larger',n,int(n[-4:])]=fs
    print('coefficient',c,'linear volume control',cosmo)
    lines=[]
    for (arm,name,N),files in groups.items():
        out=[];nraw=0
        for i,p in enumerate(files):
            data,n=audit(p,N,arm=='larger' or i in [0,len(files)//2,len(files)-1] or '--all' in sys.argv)
            out.extend(data);nraw+=n
        out.sort()
        assert all(b[0]==a[0]+100 for a,b in zip(out,out[1:]))
        if N==1024:assert len(out)==1000
        lines.append([arm,name,N,out[0][0],out[-1][0],len(out),nraw,sum(t[5]>0 for t in out),sum(t[3]!=t[4] for t in out),max(t[-1] for t in out)])
        print(*lines[-1],flush=True)
    if '--save' in sys.argv:
        with open('counts.csv','x',newline='') as out:
            w=csv.writer(out);w.writerow(['arm','start','target','first_sweep','last_sweep','measurements','raw_meshes','with_contacts','naive_SL_mismatch','max_log_error']);w.writerows(lines)
if __name__=='__main__':main()
