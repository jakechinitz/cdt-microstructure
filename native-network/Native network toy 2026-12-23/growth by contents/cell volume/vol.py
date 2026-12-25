# The paper's own cell: four faces of spin 3, total spin zero. Seven shape states. Volume operator from q = J1.(J2 x J3).
import numpy as np
def spin(j):
    m=np.arange(j,-j-1,-1);d=len(m);z=np.diag(m).astype(complex);p=np.zeros((d,d),complex)
    for i in range(d-1): p[i,i+1]=np.sqrt(j*(j+1)-m[i+1]*(m[i+1]+1))
    return [(p+p.conj().T)/2,(p-p.conj().T)/2j,z]
j=3;S=spin(j);d=7;I=np.eye(d)
import scipy.sparse as sp
def op(a,k): 
    L=[sp.identity(d)]*4;L[k]=sp.csr_matrix(a);r=L[0]
    for x in L[1:]: r=sp.kron(r,x)
    return r.tocsr()
J=[[op(S[a],k) for a in range(3)] for k in range(4)]
T=[sum(J[k][a] for k in range(4)) for a in range(3)]
# basis of total spin zero: restrict to total m=0, null of J+J-
M=np.real(T[2].diagonal());ix=np.where(abs(M)<1e-9)[0];C=sum(t@t for t in T).tocsr()[ix][:,ix].toarray();w,v=np.linalg.eigh(C);B=v[:,w<1e-6];print('shape states',B.shape[1])
def red(O): return B.conj().T@(O.tocsr()[ix][:,ix]@B)
q=sum(J[0][a]@(J[1][(a+1)%3]@J[2][(a+2)%3]-J[1][(a+2)%3]@J[2][(a+1)%3]) for a in range(3));q=red(q);e=np.linalg.eigvalsh(q);print('q levels',np.round(e,4),'squares',np.round(e**2,2))
Ach=4*np.log(2)
for lab,un in (('area = j units',Ach/3),('area = sqrt(j(j+1)) units',Ach/np.sqrt(12))):
    V=np.sqrt(2)/3*np.sqrt(abs(e))*un**1.5;print(lab,'volumes',np.round(np.sort(V),4),'mean over seven %.4f'%V.mean(),'regular cell %.4f'%(np.sqrt(2)/3*np.sqrt(8/3/np.sqrt(3)/2*0+ (4/(3*np.sqrt(3))))*Ach**1.5))
print('site volume from C.8: 1.9023; regular tetrahedron with this face area: %.4f'%((4*Ach/np.sqrt(3))**1.5/(6*np.sqrt(2))))
