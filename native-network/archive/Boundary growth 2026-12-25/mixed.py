import numpy as np,csv
from cap_data import read
from four_geometry import normals,dirs
from numba import njit
from scipy.linalg import eigh
from pathlib import Path
@njit
def make(u,p,w,pairs,h):
    M=len(u)
    cen=np.zeros_like(p)
    old_limit=0
    mats=np.zeros((M+1,9,2,8,8))
    for a in range(4,M+1):
        top=min(a+8,M)
        limit=top*(top-1)*(top-2)//6
        l=0
        for i in range(top):
            for j in range(i):
                for q in range(j):
                    for r in range(a-1 if l<old_limit else 0,a):
                        if r==i or r==j or r==q:continue
                        z=p[l,0]*u[r,0]+p[l,1]*u[r,1]+p[l,2]*u[r,2]+p[l,3]*u[r,3]
                        for f in range(4):cen[l,f]+=(.5 if z>0 else -.5)*u[r,f]
                    l+=1
        old_limit=limit
        for b in range(a,top+1):
            if not pairs[a,b]:continue
            tau=h[a,b];res=mats[a,b-a];A=res[0];B=res[1]
            l=0;delta=np.empty(4)
            for i in range(b):
                for j in range(i):
                    for q in range(j):
                        count=int(i>=a)+int(j>=a)+int(q>=a)
                        H=0.;delta[:]=0.
                        for r in range(a,b):
                            if r==i or r==j or r==q:continue
                            z=p[l,0]*u[r,0]+p[l,1]*u[r,1]+p[l,2]*u[r,2]+p[l,3]*u[r,3]
                            for f in range(4):delta[f]+=(.5 if z>0 else -.5)*u[r,f]
                            H+=.5*abs(z)
                        D=np.sqrt(tau*tau+H*H)
                        mass=w[l]*D/(1+count);p0=tau*tau/(D*D)
                        s1=(count+1)/(count+2);s2=(count+1)/(count+3)
                        s3=(count+1)/(count+4);s4=(count+1)/(count+5)
                        for f in range(4):
                            for g in range(f+1):
                                C=(1 if f==g else 0)-p0*p[l,f]*p[l,g]
                                a0=cen[l,f]*cen[l,g]
                                a1=cen[l,f]*delta[g]+cen[l,g]*delta[f]
                                a2=delta[f]*delta[g]
                                for r0 in (i,j,q):
                                    v=u[r0,f]*u[r0,g]/12.
                                    if r0>=a:a2+=v
                                    else:a0+=v
                                b0=a0+s1*a1+s2*a2
                                b1=s1*a0+s2*a1+s3*a2
                                b2=s2*a0+s3*a1+s4*a2
                                B[f,g]+=mass*b0
                                B[4+f,g]+=mass*b1
                                B[4+f,4+g]+=mass*b2
                                A[f,g]+=mass*C
                                A[f,4+g]+=mass*(C*s1+H*p[l,f]*(cen[l,g]+s1*delta[g])/(D*D))
                                if f!=g:A[g,4+f]+=mass*(C*s1+H*p[l,g]*(cen[l,f]+s1*delta[f])/(D*D))
                                A[4+f,4+g]+=mass*(C*s2+(b0+H*(p[l,f]*(s1*cen[l,g]+s2*delta[g])+p[l,g]*(s1*cen[l,f]+s2*delta[f])))/(D*D))
                        l+=1
            for f in range(4):
                for g in range(f+1):
                    res[:,g,f]=res[:,f,g]
                    res[:,4+g,4+f]=res[:,4+f,4+g]
                    B[4+g,f]=B[4+f,g]
            for f in range(4):
                for g in range(4):
                    A[4+g,f]=A[f,4+g];B[f,4+g]=B[4+g,f]
    return mats
def evaluate(x,tab,V,u):
    n=len(x);K=np.zeros((2,4*n,4*n));cap=abs(np.linalg.det(u[:4]))
    capform=np.stack([cap*np.eye(4),cap*u[:4].T@u[:4]/12])
    K[:,:4,:4]=capform;K[:,-4:,-4:]=capform
    M=np.eye(8);M[4:,:4]=-np.eye(4)
    for i,(a,b) in enumerate(zip(x,x[1:])):
        F=M if a<=b else M[:,[4,5,6,7,0,1,2,3]]
        sl=slice(4*i,4*i+8)
        K[:,sl,sl]+=F.T@tab[min(a,b),abs(b-a)]@F
    R=(3*(V[x[:-1]].sum()+2*cap)/(8*np.pi**2))**.25
    e=eigh(K[0],K[1],subset_by_index=(0,7),eigvals_only=True)*R**2
    small=K.reshape(2,n,4,n,4).sum((1,3))
    ref=eigh(*small,eigvals_only=True)*R**2
    assert (e[:4]<=ref+1.e-6).all()
    return [*ref,*e]
if __name__=='__main__':
    xs=list(read('caps_E',4,128))[::5]
    n=max(x.max() for x in xs)
    u=dirs(n,4);g=np.load('joint_4.npz')
    pairs=np.zeros((n+1,n+1),np.bool_)
    for x in xs:
        a=x[:-1];b=x[1:]
        pairs[np.minimum(a,b),np.maximum(a,b)]=True
    if not Path('mixed_matrices.npz').exists():
        p,w=normals(u);print('pairs',pairs.sum(),flush=True)
        tab=make(u,p,w,pairs,g['h'])
        np.savez_compressed(open('mixed_matrices.npz','xb'),m=tab)
    else:tab=np.load('mixed_matrices.npz')['m']
    prev=np.load('ambient_4.npz')['m']
    for a,b in zip(*np.where(pairs)):
        assert np.allclose(tab[a,b-a,:,:4,:4],prev[a,b-a],rtol=1e-8,atol=1e-7)
    with open('mixed.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow(['index']+[f'constant{j}' for j in range(4)]+[f'mixed{j}' for j in range(8)])
        for i,x in enumerate(xs):
            row=evaluate(x,tab,g['v'],u);w.writerow([5*i,*row]);print(i,np.round(row,4))
