import numpy as np,itertools
exec(open('vol.py').read().split("e=np.linalg.eigvalsh(q)")[0].replace("print('shape states',B.shape[1])",""))
dot=lambda a,b:red(sum(J[a][k]@J[b][k] for k in range(3)))
X=dot(0,1);Y=dot(0,2);Z=dot(1,2) # J1.J2, J1.J3, J1.J4=J2.J3
Id=np.eye(7);print('X+Y+Z=-12:',np.allclose(X+Y+Z,-12*Id))
u=[X+4*Id,Y+4*Id,Z+4*Id];Bm=sum(a@a for a in u);QV=1j*(X@Y-Y@X);k=np.kron
H=(3*13**4*np.eye(49)+13**2*(k(Bm,Id)+k(Id,Bm)-8*sum(k(a,a) for a in u))+52*sum(k(a@a,a)+k(a,a@a) for a in u)+k(Bm,Bm)-2*sum(k(a@a,a@a) for a in u)-144*k(QV,QV))/13**4
w,v=np.linalg.eigh(H);print('pair parent: zero states',(abs(w)<1e-9).sum(),'gap %.6f'%w[abs(w)>1e-9].min(),'(paper: 13, 1.930124)')
eq,vq=np.linalg.eigh(q);un=(4*np.log(2)/3)**1.5;V=vq@np.diag(np.sqrt(2)/3*np.sqrt(abs(eq))*un)@vq.conj().T
K=v[:,abs(w)<1e-9];VP=K.conj().T@(k(V,Id)+k(Id,V))@K;e=np.linalg.eigvalsh(VP);print('pair volumes %.5f to %.5f, mean %.5f (paper 1.63203, 4.31909, 2.86811)'%(e[0],e[-1],e.mean()))
print('one cell: ',np.round(np.linalg.eigvalsh(V),4))
for n in (3,4):
    D=7**n;Ht=np.zeros((D,D),complex)
    for i in range(n-1): Ht+=np.kron(np.kron(np.eye(7**i),H),np.eye(7**(n-2-i)))
    w3,v3=np.linalg.eigh(Ht);K3=v3[:,abs(w3)<1e-8];Vt=sum(np.kron(np.kron(np.eye(7**i),V),np.eye(7**(n-1-i))) for i in range(n));e3=np.linalg.eigvalsh(K3.conj().T@Vt@K3);print(n,'cells all locked: states',K3.shape[1],'volume %.4f to %.4f, least per cell %.4f'%(e3[0],e3[-1],e3[0]/n))
# zero-volume state: how much of it fits in the locked pair?
z0=vq[:,np.argmin(abs(eq))];s=np.kron(z0,z0);print('two zero-volume cells: weight inside the locked pair sector %.4f'%np.linalg.norm(K.conj().T@s)**2)
one=k(np.outer(z0,z0.conj()),Id);print('largest chance that one cell of a locked pair is found with zero volume %.4f'%np.linalg.eigvalsh(K.conj().T@one@K)[-1])
print('zero-volume state: mean dihedral cosines',[round(float((z0.conj()@o@z0).real)/12,3) for o in (X,Y,Z)],'spread',[round(float(((z0.conj()@o@o@z0)-(z0.conj()@o@z0)**2).real)**.5/12,3) for o in (X,Y,Z)])
