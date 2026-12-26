"""Find consistent oriented coordinates; expand into the actual metric separately."""
from birth_layout import *
from numba import njit
from sys import argv
from pathlib import Path
@njit
def eval_gradient(y,C,sign,targets,sm):
    res=np.zeros_like(y);val=0.
    d=np.zeros((4,4));g=np.zeros((4,4))
    for k in range(len(C)):
        for a in range(4):
            for b in range(4):d[a,b]=y[C[k,a+1],b]-y[C[k,0],b]
        for i in range(4):
            l=(i+1)%4;m=(i+2)%4;n=(i+3)%4
            for j in range(4):
                a=(j+1)%4;b=(j+2)%4;h=(j+3)%4
                g[i,j]=(1-2*((i+j)%2))*(d[l,a]*(d[m,b]*d[n,h]-d[m,h]*d[n,b])+d[l,b]*(d[m,h]*d[n,a]-d[m,a]*d[n,h])+d[l,h]*(d[m,a]*d[n,b]-d[m,b]*d[n,a]))
        v=0.
        for i in range(4):v+=g[0,i]*d[0,i]
        u=-v*sign[k]-targets[k]
        if u>0 and sm==0:continue
        if sm>0:
            r=np.sqrt(u*u+sm**2)
            val+=r-u
            scale=sign[k]*(1.-u/r)
        else:
            val+=u*u
            scale=-2*sign[k]*u
        for i in range(4):
            for j in range(4):
                res[C[k,i+1],j]+=scale*g[i,j]
                res[C[k,0],j]-=scale*g[i,j]
    return val,res
def solve(y,targets,sm=0,maxiter=500,free_top=True,toponly=False):
    Y=y.copy()
    ind=np.ones_like(y,bool)
    ind[rim+[20,71,101]+[j+51 for j in rim]]=False
    ind[51:,3]=False
    if toponly:ind[:51]=False
    if not free_top:ind[51:]=False
    def fun(v):
        Y[ind]=v
        if toponly:
            loss,g=eval_gradient(Y,c[:960:4],sign[:960:4],targets[:960:4],sm)
        else:loss,g=eval_gradient(Y,c,sign,targets,sm)
        return loss,g[ind]
    result=minimize(fun,Y[ind],jac=True,method='L-BFGS-B',bounds=[(-1.1,1.1) if j<3 else (.01,.99) for i,j in np.argwhere(ind)],
                    options={'maxiter':maxiter,'ftol':1e-17,'gtol':1e-13,'maxcor':20})
    Y[ind]=result.x
    v=-det(Y)*sign
    print('loss, iter',result.fun,result.nit,'min',v.min(),'bad',sum(v<=1.e-9),'by split',*[sum(v[j:960:4]<=1e-9) for j in range(4)],'cap',sum(v[960:]<=1e-9),'top min',min(v[:960:4]),'sum',sum(v),flush=True)
    return Y
def harmonic(Y):
    A=np.zeros((102,102))
    for t in c:
        for i,j in combinations(t,2):A[i,j]=A[j,i]=1
    L=np.diag(A.sum(axis=0))-A
    active=[j for j in range(51) if j not in rim+[20]]
    Y[active]=0
    Y[active]=np.linalg.solve(L[np.ix_(active,active)],-(L@Y)[active])
    return Y
def start(skew=0.,k=.35):
    Y=init(False);Y[:,2]/=k
    Y[rim,2]*=skew
    Y[np.array(rim)+51,2]*=skew
    return Y
def check_solution(Y):
    v=-sign*det(Y)
    return min(v)>1.e-7
def go():
    y=start()
    t=np.full(len(c),.004)
    y=solve(y,t,toponly=True)
    if min(-det(y)[0:960:4]*sign[0:960:4])<1e-7:
        for seedidx in range(5):
            y=start()
            y[51:71,:3]+=np.random.default_rng(seedidx).normal(size=(20,3))*.05
            y[np.array(rim)+51,:3]=y[rim,:3]
            y=solve(y,t,toponly=True)
            if min(-det(y)[0:960:4]*sign[0:960:4])>1e-7:break
    y=harmonic(y)
    y=solve(y,t,sm=.001,maxiter=1000)
    y=solve(y,t,maxiter=2000)
    if check_solution(y):
        p=Path('planar_seed.npy')
        if not p.exists():np.save(p,y)
        for frac in np.arange(.1,1.01,.1):
            x=start(frac)
            y[rim,2]=x[rim,2];y[np.array(rim)+51,2]=x[rim,2]
            y=solve(y,t,maxiter=800)
            if not check_solution(y):break
        if check_solution(y) and frac>.99:
            p=Path('skew_seed.npy')
            if not p.exists():np.save(p,y)
if __name__=='__main__':go()
