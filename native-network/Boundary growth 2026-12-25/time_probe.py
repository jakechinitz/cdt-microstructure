"""Continuum slab quadratic forms on time-dependent test functions."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,csv,sys
from numba import njit
from four_geometry import dirs,normals
from pathlib import Path
from scipy.linalg import eigh
@njit
def coeffs(p,w,u,a,b,t):
    v=np.zeros(4);k=np.zeros(4)
    l=0
    for i in range(b):
        for j in range(i):
            for q in range(j):
                h=0.
                for r in range(a,b):
                    h+=.5*abs(p[l,0]*u[r,0]+p[l,1]*u[r,1]+p[l,2]*u[r,2]+p[l,3]*u[r,3])
                d=np.sqrt(t*t+h*h)
                c=int(i>=a)+int(j>=a)+int(q>=a)
                v[c]+=w[l]*d
                k[c]+=w[l]/d
                l+=1
    return v,k

def plans():
    for folder,seeds,sizes in [('together',[0,1],[80]),('together',[2],[20,28,40,56,80]),('extended',[3],[64,96,128])]:
        for seed in seeds:
            for L in sizes:
                paths=sorted(Path(folder).glob(f'd{seed}_{L}_*_*.npz'))
                assert len(paths)==3
                for chain,path in enumerate(paths):
                    with np.load(path) as f:
                        x=f['m']
                        for j,r in enumerate(x[np.arange(10)*(len(x)//10)+len(x)//20]):
                            yield seed,L,chain,j,r
def tables(seed,hist,tag='forms'):
    path=Path(f'{tag}_{seed}.npz')
    if path.exists():return
    z=np.load(f'joint_{seed}.npz')
    u=dirs(len(z['v'])-1,seed)
    p,w=normals(u)
    v=np.zeros((*z['C'].shape,4));k=np.zeros_like(v)
    pairs=sorted(set(tuple(sorted([i,j])) for x in hist for i,j in zip(x,np.roll(x,-1))))
    err=0.
    for a,b in pairs:
        if a==b:
            v[a,a,0]=k[a,a,0]=z['v'][a]
        else:v[a,b],k[a,b]=coeffs(p,w,u,a,b,z['h'][a,b])
        err=max(err,abs(v[a,b]@(1/np.arange(1,5))/z['C'][a,b]-1))
    print('forms',seed,len(pairs),err,flush=True)
    np.savez_compressed(open(path,'xb'),v=v,k=k,err=err)
def forms(z,x,refine=1):
    y=np.roll(x,-1);a=np.minimum(x,y);b=np.maximum(x,y)
    # Upper triangle stores the smaller-to-larger expansion. A reversed slab reverses the integral.
    v=z['v'][a,b];k=z['k'][a,b];nz=x>y
    assert (v[:,0]>0).all()
    xx,w=np.polynomial.legendre.leggauss(4)
    s=(np.arange(refine)[:,None]+(1+xx)/2)/refine
    poly=np.stack([s**r for r in range(4)])
    V=v@poly.reshape(4,-1);K=k@poly.reshape(4,-1)
    V[nz]=V[nz,::-1];K[nz]=K[nz,::-1]
    V=V.reshape(-1,4);K=K.reshape(-1,4);w=w/(2*refine)
    return V@w,V@(w*(1+xx)/2),V@(w*((1+xx)/2)**2),K@w*refine**2
def pencil(data,wrap,R,cap=0.):
    v,h,j,k=data
    n=len(v)+int(not wrap)
    I=np.arange(len(v));J=(I+1)%n
    B=np.zeros((n,n));A=np.zeros_like(B)
    B[I,I]+=v-2*h+j;B[J,J]+=j
    B[I,J]=B[J,I]=h-j
    B[0,0]+=cap;B[-1,-1]+=cap
    A[I,I]+=k;A[J,J]+=k
    A[I,J]=A[J,I]=-k
    e,Z=eigh(A,B,subset_by_index=(0,3))
    assert abs(e[0]*R*R)<1e-5 and e[1]>0
    y=Z[I,1];d=Z[J,1]-y
    mass=v*y*y+2*h*d*y+j*d*d
    mass[0]+=cap*Z[0,1]**2;mass[-1]+=cap*Z[-1,1]**2
    assert abs(mass.sum()-1)<1e-5
    return e[1:4]*R**2,mass
def core(v,frac):
    n=len(v);i=v.argmax();l=i;r=i
    while i-l<n-1 and v[(l-1)%n]>=v[i]*frac:l-=1
    while r-l<n-1 and v[(r+1)%n]>=v[i]*frac:r+=1
    return np.arange(l,r+1)%n
def smooth(frac,n=200):
    end=np.arccos(frac**(1/3));dt=2*end/n
    x,w=np.polynomial.legendre.leggauss(6);s=(1+x)/2
    v=np.cos((np.arange(n)[:,None]+s)*dt-end)**3*w*dt/2
    return pencil([v.sum(1),v@s,v@(s*s),v.sum(1)/dt**2],False,1)[0]
def read(x,z,V,refine=1):
    data=forms(z,x,refine)
    R=(3*(V[x]-V[4]).sum()/(8*np.pi**2))**.25
    v,h,j,k=data
    vals,mass=pencil(data,True,R)
    low=v<.01*v.max()
    flat,unitmass=pencil([v,h,j,v*refine**2],True,R)
    result=[len(x),R,low.sum()/refine,v[low].sum()/v.sum(),mass[low].sum(),*vals,*flat]
    for frac in (.001,.01,.05):
        a=core(v,frac);sl=[c[a] for c in data];ev,_=pencil(sl,False,R)
        ev0,_=pencil([v[a],h[a],j[a],v[a]*refine**2],False,R)
        result.extend([len(a)/refine,*ev,*ev0])
    return result
if __name__=='__main__':
    paths=list(plans())
    for seed in range(4):tables(seed,[x for s,l,c,j,x in paths if s==seed])
    print('references',[(f,smooth(f)) for f in (0,.001,.01,.05)],flush=True)
    with open(sys.argv[1],'x',newline='') as f:
        w=csv.writer(f);w.writerow('seed L chain sample T R low_ticks low_volume low_mass eig1 eig2 eig3 uniform1 uniform2 uniform3'.split()+[k+tag for tag in ('a','b','c') for k in ['nt','eig1','eig2','eig3','uniform1','uniform2','uniform3']])
        for s in range(4):
            z=dict(np.load(f'forms_{s}.npz'));V=np.load(f'joint_{s}.npz')['v']
            for seed,L,chain,j,x in paths:
                if seed!=s:continue
                row=read(x,z,V)
                w.writerow([seed,L,chain,j,*row])
                if j==chain==0:print(s,L,np.round(row[:8]+row[18:22],3),flush=True)
            f.flush()
