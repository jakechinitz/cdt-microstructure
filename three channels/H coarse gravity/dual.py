import os,sys,psutil,time,json,gzip,hashlib,numpy as np
from pathlib import Path
from numba import njit
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
base=Path('C:/cdt_phase_test/large_volume_2026-12-08/runs')
@njit
def numbers(raw,start,end,n):
 out=np.empty(n,np.int64);v=0;used=False;i=0
 for j in range(start,end):
    t=raw[j]
    if 48<=t<=57:v=v*10+t-48;used=True
    elif used:
        assert i<n
        out[i]=v;i+=1;v=0;used=False
 assert i==n
 return out
@njit
def remap(keys,array):
 table={v:i for i,v in enumerate(keys)}
 assert len(table)==len(keys)
 a=np.empty(array.shape,np.int32)
 for i in range(len(a)):
    for j in range(5):a[i,j]=table[array[i,j]]
 return a
@njit
def verify(v,n):
 for i in range(len(n)):
    for j in range(5):
        z=n[i,j]
        assert i!=z
        for r in range(j):assert n[i,r]!=z
        back=0;common=0
        for k in range(5):
            if n[z,k]==i:back+=1
            for l in range(5):
                if v[i,k]==v[z,l]:common+=1
        assert common==4 and back==1
@njit
def advance(x,y,n,count):
 for repeat in range(count):
    for i in range(len(n)):
        u=5*x[i,0];v=5*x[i,1]
        for j in range(5):
            k=n[i,j];u+=x[k,0];v+=x[k,1]
        y[i,0]=u*.1;y[i,1]=v*.1
    x,y=y,x
 return x,y
def probe(name,t):
 d=base/name;s=int((d/'start_sweep.txt').read_text())
 ref=next(r for r in map(json.loads,open(d/'op2_log.jsonl')) if r['sweep']==s+t)
 f=d/'snapshots'/('state_%d.json.gz'%(s+t))
 raw=gzip.open(f,'rb').read();sha=hashlib.sha256(raw).hexdigest();assert sha==ref['state_sha256']
 n4=ref['N4'];n0=ref['N0']
 def decode(key,k):
    l=raw.index(b'{',raw.index(key));h=raw.index(b'}',l)+1
    return numbers(np.frombuffer(raw,'u1'),l,h,k)
 a=decode(b'"vtime"',n0*2).reshape(-1,2)
 p=decode(b'"pent"',n4*6).reshape(-1,6)
 b=decode(b'"nbr"',n4*6).reshape(-1,6)
 del raw
 if not np.array_equal(b[:,0],p[:,0]):b=b[np.argsort(b[:,0])[np.argsort(np.argsort(p[:,0]))]]
 assert np.array_equal(b[:,0],p[:,0])
 n=remap(p[:,0],b[:,1:]);v=remap(a[:,0],p[:,1:])
 del p,b
 verify(v,n)
 O=np.zeros(80,int);np.maximum.at(O,a[:,1],np.bincount(v.ravel()))
 assert O.tolist()==ref['O'] and np.bincount(a[:,1]).tolist()==ref['nv']
 times=a[:,1][v];times[times==79]=-1
 # Replace -1 with 79 for slabs 78/79 only.
 times[times.max(axis=1)==78]=(times[times.max(axis=1)==78]+80)%80
 assert np.all(np.ptp(times,axis=1)==1)
 loc=times.mean(1);neck=abs(loc-loc.round())<.25
 layer=loc[neck].round().astype(int)%80
 mass=np.bincount(layer,minlength=80)
 assert sum(mass)==ref['N41'] and np.all(mass%2==0) and min(mass)>0
 theta=2*np.pi*loc/80
 x=np.stack([np.cos(theta),np.sin(theta)],axis=1);y=np.empty_like(x)
 initial=x[neck].copy();tot=x.sum(0);last=0
 results={}
 for length in [4,16,64,256]:
    x,y=advance(x,y,n,length-last);last=length
    assert np.max(abs(x.sum(0)-tot))<1.e-5
    move=2*(1-(x[neck]*initial).sum(axis=1))*(80/(2*np.pi))**2
    assert min(move)>0
    results[length]=(np.bincount(layer,weights=move,minlength=80)/mass).tolist()
 return dict(name=name,t=t,sha=sha,n4=n4,nv=ref['nv'],O=ref['O'],mass=mass.tolist(),ms=results)
if __name__=='__main__':
 with open(sys.argv[1],'x')as output:
    tic=time.time()
    for name in sys.argv[2:]:
        for t in ([120000,180000,240000,300000] if name.startswith('C') else [400000,460000,520000,580000]):
            r=probe(name,t); print(json.dumps(r),file=output,flush=True)
            print(name,t,round(time.time()-tic,2),flush=True)
