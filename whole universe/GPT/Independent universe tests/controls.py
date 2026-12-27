from shape import *
import csv
from scipy.spatial.distance import cdist
from catalogue import seed
from edge_move import refine
def unit(n,k,g):
    x=g.normal(size=(n,k+1))
    return x/np.linalg.norm(x,axis=1)[:,None]
def dist(k,n,g,r):
    if k.startswith('S') and 'x' not in k:
        x=unit(n,int(k[1]),g)
        return lambda i,j:r*np.arccos(np.clip(x[i]@x[j].T,-1,1))
    if 'x' in k:
        x=unit(n,int(k[1]),g);y=unit(n,int(k[4]),g)
        return lambda i,j:r*np.hypot(np.arccos(np.clip(x[i]@x[j].T,-1,1)),np.arccos(np.clip(y[i]@y[j].T,-1,1)))
    if k=='pinch':
        x=unit(n,4,g);a=g.random(n)>.5;b=np.arccos(x[:,0])
        return lambda i,j:r*np.where(a[i,None]==a[j],np.arccos(np.clip(x[i]@x[j].T,-1,1)),b[i,None]+b[j])
    if k=='torus4':
        x=g.random((n,4))
        def length(i,j):
            z=np.abs(x[i,None,:]-x[j])
            return r*np.pi*np.linalg.norm(np.minimum(z,1-z),axis=2)
        return length
    raise ValueError(k)
def test(k,run):
    g=np.random.default_rng(7312+run);a=96;l=128;n=6144
    fn=dist(k,n,g,24)
    d=fn(np.arange(2*a),np.arange(2*a+l,n))
    h=np.arange(2*a,2*a+l);G=fn(h,h)
    np.fill_diagonal(G,0)
    return score(d[:a],d[a:],G)
if __name__=='__main__':
    with open('controls.csv','x',newline='') as f:
        for k in ['S4','S3','S5','torus4','S2xS2','S3xS1','pinch']:
            rows=[]
            for run in range(8):
                z,_=test(k,run);rows.append(z)
                if not f.tell():w=csv.DictWriter(f,fieldnames=['model','run',*z]);w.writeheader()
                w.writerow(dict(model=k,run=run,**z))
            print(k,[(s,round(np.mean([z[s] for z in rows]),4)) for s in ('cdf','gram','local_dimension')],sum(z['screen']=='compatible' for z in rows),flush=True)
    with open('native_screen.csv','x',newline='') as f:
        for nt in (4,7):
            for how in ('seed','concentrated','spread'):
                K,T=seed(nt);ab=[(5*t+i,5*((t+1)%nt)+i) for t in range(nt) for i in (0,4)]
                for j in range(0 if how=='seed' else 32):
                    i=0 if how=='concentrated' else j%len(ab)
                    u,v=ab[i]
                    K,T,m=refine(K,T,tuple(sorted((u,v))));ab[i]=(m,v)
                z,_=probe(sorted(K))
                if not f.tell():w=csv.DictWriter(f,fieldnames=['nt','mode',*z]);w.writeheader()
                w.writerow(dict(nt=nt,mode=how,**z))
                print(nt,how,z['median'],z['screen'])
