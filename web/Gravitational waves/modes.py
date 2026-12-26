import numpy as np, sympy as sp
n3=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
E=np.c_[n3,np.ones(4)/3]           # link vectors, space + time
def setup(real):
    eta=np.diag([1,1,1,-1. if real else 1.]);th=np.linalg.inv(E).T   # dual covectors rows th[f]·E[g]=delta
    low=E@eta;H=[np.outer(th[f],low[f])+np.outer(low[f],th[f]) for f in range(4)];return eta,H
def ein(h,K,eta): # linear Einstein tensor for h e^{iKx}, lower indices
    up=eta;tr=np.trace(up@h);Ku=up@K;K2=K@Ku;hK=h@Ku;KhK=Ku@hK
    R=.5*(np.outer(K,hK)+np.outer(hK,K)-0*h)-.5*(np.outer(K,K)*tr)
    R=-(-R)-0  # placeholder kept simple
    Ric=.5*(-np.outer(K,hK)-np.outer(hK,K)+K2*h+np.outer(K,K)*tr);Rs=np.trace(up@Ric)
    return Ric-.5*eta*Rs,Ric
def table(K,real):
    eta,H=setup(real);M=np.zeros((4,4),complex)
    for g in range(4):
        G,_=ein(H[g].astype(complex),K.astype(complex),eta)
        for f in range(4): M[f,g]=np.sum((eta@H[f]@eta)*G)
    return M
def modes(k):
    # det M is a polynomial in w: fit it
    ws=np.exp(2j*np.pi*np.arange(16)/16)*1.3;d=np.array([np.linalg.det(table(np.r_[k,-w],True)) for w in ws]);c=np.fft.fft(d)/16/1.3**np.arange(16)
    c=np.where(abs(c)<1e-10*abs(c).max(),0,c);p=np.trim_zeros(c[::-1],'f');return p,np.roots(p)
if __name__=='__main__':
    rng=np.random.default_rng(1)
    eta,H=setup(True)
    for nm,k in [('x',[1,0,0]),('diagonal 111',np.ones(3)/3**.5),('110',np.array([1,1,0])/2**.5)]+[('random',(lambda v:v/np.linalg.norm(v))(rng.normal(size=3))) for _ in range(4)]:
        k=np.array(k,float);p,r=modes(k);print(nm,np.round(k,2),'degree',len(p)-1,'speeds',np.round(np.sort_complex(r),4))
        for sgn in (1,):
            u,s,v=np.linalg.svd(table(np.r_[k,-1.],True));print('    at light speed: table singular values',np.round(s,4))
