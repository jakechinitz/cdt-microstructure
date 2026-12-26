import numpy as np, itertools as it, sys
from scipy.linalg import expm
from loops import *
from channels import pack,Ks,b
def Emat(c):return np.c_[c*np.ones(4),d]
def grid(L):
    x=2*np.pi*(np.arange(L)+.5)/L-np.pi;return np.array(np.meshgrid(x,x,x,x,indexing='ij')).reshape(4,-1).T
def f(g,q,fix=(1,2,4,8)):              # correction per event. fix = four lengths used to pin the relabelings
    k=Ks(pack(g),q);I=[ix[m] for m in SUB if m not in fix];Z=np.exp(1j*q);ld=np.linalg.slogdet(k[:,I][:,:,I])[1]
    E=np.linalg.cholesky(g).T;R=np.array([2*(bit(m)@E.T)[None,:]*(np.prod(Z**bit(m),1)-1)[:,None] for m in fix]).transpose(1,0,2)
    return np.mean(.5*ld-np.linalg.slogdet(R)[1])
lens=lambda g:sum(np.log(bit(m)@g@bit(m)) for m in SUB)
def shape(c,H=None):                   # web with tick length c, squeezed by exp(H) in space-time, volume 1
    E=Emat(c)
    if H is not None:E=E@expm(H/2)
    E=E/abs(np.linalg.det(E))**.25;return E@E.T
if __name__=='__main__':
    q=grid(8);g=shape(1/3);print('two ways of pinning relabelings: %.5f %.5f'%(f(g,q),f(g,q,(1,3,7,15))))
    print('size of web x lambda in l^2: change / ln(lambda) = %.4f (should be -7.5)'%((f(1.3*g,q)-f(g,q))/np.log(1.3)))
    print('1. correction against tick length, volume fixed (all of these are the same flat space)')
    for L in (8,12):
        q=grid(L);print('   grid',L,' '.join('%.3f:%.4f'%(c,f(shape(c),q)) for c in (.15,.2,.2582,.3333,.45,.6)))
    basis=[]
    for i in range(4):
        for j in range(i+1,4):
            H=np.zeros((4,4));H[i,j]=H[j,i]=1/np.sqrt(2);basis.append(H)
    for v in ([1,-1,0,0],[1,1,-2,0],[1,1,1,-3]):v=np.array(v,float);basis.append(np.diag(v/np.linalg.norm(v)))
    def hess(F,c,e=.02):
        F0=F(shape(c));n=9;p=[F(shape(c,e*B)) for B in basis];m=[F(shape(c,-e*B)) for B in basis];M=np.zeros((9,9))
        for i in range(9):
            M[i,i]=(p[i]+m[i]-2*F0)/e**2
            for j in range(i):M[i,j]=M[j,i]=(F(shape(c,e*(basis[i]+basis[j])))+F(shape(c,-e*(basis[i]+basis[j])))-p[i]-m[i]-p[j]-m[j]+2*F0)/(2*e**2)
        return (np.array(p)-np.array(m))/(2*e),M
    out={}
    for c,nm in ((1/np.sqrt(15),'most even web (five equal directions)'),(1/3,'your web, tick = 1/3')):
        for L in (6,8,10):
            q=grid(L);G1,M=hess(lambda g:f(g,q),c);out[nm]=(G1,M);print('2.',nm,'grid',L,' push',np.round(np.linalg.norm(G1),4),' cost of squeezing, nine shapes',np.round(np.linalg.eigvalsh(M),3))
        Gl,Ml=hess(lens,c);print('   same for a power of the lengths, sum ln l^2: push %.4f'%np.linalg.norm(Gl),np.round(np.linalg.eigvalsh(Ml),3));out[nm]+=(Gl,Ml)
    np.savez('strength.npz',M=out['most even web (five equal directions)'][1],Ml=out['most even web (five equal directions)'][3],basis=np.array(basis),M3=out['your web, tick = 1/3'][1],G3=out['your web, tick = 1/3'][0],Ml3=out['your web, tick = 1/3'][3],Gl3=out['your web, tick = 1/3'][2])
