import numpy as np
d=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3);sg=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
s=[]
for v in d:
    w,U=np.linalg.eigh(np.einsum('a,aij->ij',v,sg));s.append(U[:,1])
V=np.array(s).conj()/np.sqrt(2);G=V@V.conj().T;S=2*G-np.eye(4)
if __name__=='__main__':
    print('lossless',abs(S@S.conj().T-np.eye(4)).max(),'projector',abs(G@G-G).max());rng=np.random.default_rng(0);n=rng.normal(size=(500,3));n/=np.linalg.norm(n,axis=1)[:,None]
    for k in(.4,.2,.1,.05):
        a=[]
        for v in n:
            e=np.angle(np.linalg.eigvals(np.diag(np.exp(-1j*k*d@v))@S));e=np.sort(abs(e))[:2];a.append(e/k)
        a=np.array(a);print('k %.2f speed %.6f spread over directions %.1e, difference of two spins %.1e'%(k,a.mean(),a.mean(1).std()/a.mean(),abs(a[:,0]-a[:,1]).max()))
