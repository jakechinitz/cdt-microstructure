"""Exact one-generator Regge slabs with a monotone solve for the volume clock."""
from zones import dirs,volumes
import numpy as np
from numba import njit
from pathlib import Path
import sys,csv
pi=np.pi
@njit
def normal(a,b,c):
    out=np.zeros(4)
    for k in range(4):
        i=(k+1)%4;j=(k+2)%4;l=(k+3)%4
        out[k]=a[i]*(b[j]*c[l]-b[l]*c[j])+a[j]*(b[l]*c[i]-b[i]*c[l])+a[l]*(b[i]*c[j]-b[j]*c[i])
    out[1]*=-1;out[3]*=-1
    return out
@njit
def normals(d):
    n=len(d)
    p=np.empty((n*(n-1)*(n-2)//6,4));v=np.empty(len(p))
    r=0
    for k in range(n):
        for j in range(k):
            for i in range(j):
                a=normal(d[i],d[j],d[k])
                norm=np.sqrt(a@a)
                p[r]=a/norm;v[r]=2*norm;r+=1
    return p,v
@njit
def project(p,u):
    return .25*(p@u)**2
@njit
def level(w,q,delta,x):
    y=delta*x;dy=delta
    for j in range(len(w)):
        h=np.sqrt(x*x+q[j])
        y+=w[j]*h
        if h>0:dy+=w[j]*x/h
    return y,dy
@njit
def inverse(w,q,delta,a,b):
    thickness=np.zeros(9)
    for n in range(1,9):
        target=(a+b)/(2*n)
        if level(w,q,delta,0.)[0]>=target:break
        x=1./n
        for _ in range(25):
            y,dy=level(w,q,delta,x)
            if abs(y-target)<target*1e-11:break
            x-=(y-target)/dy
        assert x>0 and abs(level(w,q,delta,x)[0]/target-1)<1e-10
        thickness[n]=x
    return thickness
def bend(d,t):
    return .5*t+np.sqrt(t*t+.25*(1-(d[:-1]@d[-1])**2)).sum()
def check():
    raw=np.genfromtxt('slabs.csv',names=True,delimiter=',')
    with open('checked4.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('seed m tau dB dV delta_fixed_volume'.split());errors=[]
        for row in raw:
            m=int(row['m']);s=int(row['seed']);tau=row['tau']
            d=dirs(m+1,s);v=volumes(d@d.T);a,b=v[-2:]
            p,g=normals(d[:-1])
            q=project(p,d[-1])
            V=level(g,q,.5*(b-a),tau)[0];B=bend(d,tau)*4*pi
            vals=(s,m,tau,B-row['bend4'],V-row['vol4'],row['bend4']-4*pi*(m+.5)*2*row['vol4']/(a+b))
            w.writerow(vals);errors.append(vals[3:])
    err=np.array(errors);print('formula errors B V, matched min max',abs(err[:,:2]).max(0),err[:,2].min(),err[:,2].max(),flush=True)
    assert abs(err[:,:2]).max()<1e-6
def make(seed,M=155):
    path=Path(f'geom4_{seed}.npz')
    if path.exists():return
    d=dirs(M,seed);v=volumes(d@d.T)
    P,W=normals(d)
    h=np.zeros((M,9));S=np.zeros_like(h)
    for m in range(4,M):
        l=m*(m-1)*(m-2)//6
        a,b=v[m:m+2]
        assert abs(W[:l].sum()/a-1)<1e-9
        h[m]=inverse(W[:l],project(P[:l],d[m]),.5*(b-a),a,b)
        for n in range(1,9):
            if h[m,n]>0:S[m,n]=bend(d[:m+1],h[m,n])
    G=np.full((M+1,M+1),np.inf);C=np.zeros_like(G)
    for m in range(4,M+1):
        C[m,m]=v[m];G[m,m]=m
        for n in range(1,min(8,M-m)+1):
            if (h[m:m+n,n]>0).all():
                G[m,m+n]=G[m+n,m]=S[m:m+n,n].sum()
                C[m,m+n]=C[m+n,m]=.5*(v[m:m+n]+v[m+1:m+n+1]).mean()
    assert np.isfinite(G[4:-1,4:][np.arange(M-4),np.arange(M-4)+1]).all()
    print(seed,'max step',max(np.diff(np.argwhere(np.isfinite(G)),axis=1).ravel()),'example cost minus mean', [round(G[m,m+1]-m-.5,5) for m in [10,25,50,100]],flush=True)
    np.savez(open(path,'xb'),B=G,C=C,v=v,h=h)
if __name__=='__main__':
    check()
    for seed in map(int,sys.argv[1:]):make(seed)
