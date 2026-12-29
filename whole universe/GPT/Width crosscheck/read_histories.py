from pathlib import Path
import numpy as np,struct,tarfile,csv,sys
sys.path.append('../Long relocation')
from manage import history,starts
import os
root=Path('../../Free webs 2026-12-26/Whole universe').resolve()
def signed_vol(rows):
    n=len(rows);v=rows[:,:5].astype(np.int64)
    i,j=np.triu_indices(5,1)
    g=np.zeros_like(v);g[:,i]-=0
    for r,(a,b) in enumerate(zip(i,j)):
        g[:,a]-=rows[:,5+r];g[:,b]+=rows[:,5+r]
    sd=np.sign(g)
    step=sd*(((sd==1).sum(1,keepdims=True)==1)&(sd==1)|((sd==-1).sum(1,keepdims=True)==1)&(sd==-1))
    # Pair tetrahedral facets by their sorted vertex names, keeping the orientation contribution of the omitted apex.
    faces=np.stack([np.sort(np.delete(v,t,axis=1),axis=1) for t in range(5)],axis=1)
    idx=faces.reshape(-1,4)@np.array([1,32768,32768**2,32768**3],np.int64)
    a=idx.argsort().reshape(-1,2)
    assert (idx[a[:,0]]==idx[a[:,1]]).all() and (np.diff(idx[a[:,0]])>0).all()
    nb=np.empty(len(idx),int);nb[a.ravel()]=a[:,::-1].ravel()//5;nb=nb.reshape(n,5)
    assert (step.ravel()[a].sum(axis=1)==0).all()
    b=np.full(n,999999,dtype=int);b[0]=0;front=np.array([0])
    while len(front):
        r=nb[front];nextb=b[front,None]+step[front];q=b[r]==999999
        b[r[q]]=nextb[q];front=np.unique(r[q])
    assert max(b)<999999 and np.gcd.reduce(abs(b[:,None]+step-b[nb]).ravel())==10
    return np.bincount(b%10,minlength=10)
def small():
    from itertools import combinations
    sys.path.append('../Contact bridge')
    import degree
    with tarfile.open(root/'Start agreement check/data.tar.gz') as ar,open('small.csv','x',newline='') as out:
        w=csv.writer(out)
        for n in ['thin','spread','cA','cB']:
            f=ar.extractfile(n+'.bin');prev=0
            while hdr:=f.read(8):
                s,m=struct.unpack('<ii',hdr)
                assert s==prev+20;prev=s
                r=np.frombuffer(f.read(m*30),'<i2').reshape(m,15)
                z=signed_vol(r)
                if s in (20,5000,10000):
                    import inspect
                    src=inspect.getsource(degree.degree).replace('    return p','    return np.bincount([h[l]%10 for l in range(len(rows))],minlength=10)')
                    env=dict(vars(degree),np=np);exec(src,env)
                    assert np.array_equal(z,env['degree'](r.astype(int).tolist()))
                w.writerow([n,s,*z])
            print(n,prev,flush=True)
def arrays():
    r=list(csv.reader(open('small.csv')))
    for n in ['thin','spread','cA','cB']:
        yield '512 ordinary',n,np.array([t[2:] for t in r if t[0]==n],float)
    for arm in ['mixed','relocation']:
        for n in starts:
            if arm=='mixed':paths=sorted((root/'Long mixed run/data').glob(n+'_0*.vol'))
            else:
                prev=Path.cwd();os.chdir('../Long relocation')
                try:paths=[Path(h['stem']+'.vol').resolve() for h in history(n)]
                finally:os.chdir(prev)
            v=np.array([q for p in paths for q in csv.reader(open(p))],float)
            assert np.array_equal(v[:,0],np.arange(10,100001,10)) and (v[:,5:].sum(1)==v[:,1]).all()
            yield '1024 '+arm,n,v[:,5:]
if __name__=='__main__':small()
