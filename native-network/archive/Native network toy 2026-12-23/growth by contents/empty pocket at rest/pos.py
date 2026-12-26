# variant B: every cell is a solid piece of flat space given by corner positions. Cells must fit face to face (equal lengths).
from cont2 import *
import scipy.sparse as sp,scipy.sparse.linalg as sl_
sg=float(sys.argv[1]);seed=int(sys.argv[2]);tm=float(sys.argv[3]);kf=int(sys.argv[4]) if len(sys.argv)>4 else 9
w,x0,tab=setup(1);nt=len(w.T);cv=[sorted({v for v in w.T[w.cell==c].ravel()},key=lambda v:(v==w.cs[c],v)) for c in range(w.nc)];assert all(len(v)==15 and v[-1]==w.cs[c] for c,v in enumerate(cv))
loc=np.array([[cv[w.cell[t]].index(v) for v in w.T[t]] for t in range(nt)]);G=w.cell[:,None]*15+loc  # global slot per tet corner
frz=np.zeros(w.nc,bool)
if kf<9:
    sls,L=slices();fc=defaultdict(set)
    for a,b in zip(w.cell,w.face): fc[b].add(a)
    o=w.ev(np.log(np.array([L[q] for q in w.keys])));d={c:0 for c in range(w.nc) if o['v'][c]/V0<.5}
    for _ in range(9):
        for a,b in fc.values():
            for p,q in ((a,b),(b,a)):
                if p in d and d[p]==_ and q not in d: d[q]=_+1
    frz=np.array([d[c]>kf for c in range(w.nc)])
free=np.repeat(~frz,45)
# starting positions by classical scaling from tet lengths: build cell from distances (regular cage known flat)
q0=np.exp(x0)
def build(c):
    P={};ts=[t for t in range(nt) if w.cell[t]==c];cc=w.cs[c];P[cc]=np.zeros(3);el={}
    for t in ts:
        for j,(a,b) in enumerate(PR): el[w.T[t][a],w.T[t][b]]=el[w.T[t][b],w.T[t][a]]=q0[w.te[t,j]]
    t=ts[0];_,A,B,D=w.T[t];a=el[cc,A]**.5;P[A]=np.array([a,0,0]);bx=(el[cc,A]+el[cc,B]-el[A,B])/2/a;P[B]=np.array([bx,(el[cc,B]-bx*bx)**.5,0]);M=np.array([P[A],P[B]]);rhs=np.array([(el[cc,A]+el[cc,D]-el[A,D])/2,(el[cc,B]+el[cc,D]-el[B,D])/2]);xy=np.linalg.solve(M[:,:2],rhs);P[D]=np.array([*xy,(el[cc,D]-xy@xy)**.5]);todo=set(ts)-{t}
    while todo:
        for t in list(todo):
            m=[v for v in w.T[t] if v not in P]
            if len(m)==0: todo.remove(t);continue
            if len(m)==1:
                v=m[0];kn=[u for u in w.T[t] if u!=v and u!=cc];oth=None
                for t2 in ts:
                    if set(kn)<=set(w.T[t2]) and t2!=t: oth=[u for u in w.T[t2] if u!=cc and u not in kn][0]
                M=np.array([P[u] for u in kn]);r=np.array([(el[cc,u]+el[cc,v]-el[u,v])/2 for u in kn]);p0=np.linalg.lstsq(M,r,rcond=None)[0];nn=np.cross(M[0],M[1]);nn/=np.linalg.norm(nn);h=max(0,el[cc,v]-p0@p0)**.5;P[v]=p0-np.sign(P[oth]@nn)*h*nn;todo.remove(t)
    return np.array([P[v] for v in cv[c]])
X0=np.array([build(c) for c in range(w.nc)])
# face matching: for every surface edge, all (face, cell) uses; pair the two cells of each face
use=defaultdict(dict)
for t in range(nt):
    for j in (3,4,5): use[w.face[t],w.te[t,j]].setdefault(w.cell[t],(t,j))
mt=[tuple(v.values()) for v in use.values()];assert all(len(v)==2 for v in mt);print('matching conditions',len(mt),flush=True)
A16=lambda t:2*(t[...,0]*t[...,1]+t[...,0]*t[...,2]+t[...,1]*t[...,2])-(t**2).sum(-1)
rep=np.zeros(w.ne);np.add.at(rep,w.te.ravel(),1);su=w.kind!=0;vk=np.array([v not in set(w.cs) for v in range(w.nv)]);vix=np.cumsum(vk)-1;nR=vk.sum()
def ev(X,jac=True):
    P=X.reshape(-1,3)[G];Q=np.stack([((P[:,a]-P[:,b])**2).sum(-1) for a,b in PR],1);e1,e2,e3=P[:,1]-P[:,0],P[:,2]-P[:,0],P[:,3]-P[:,0];orr=np.einsum('ij,ij->i',np.cross(e1,e2),e3)
    th,vol,det=w.tet(Q);q=np.bincount(w.te.ravel(),Q.ravel(),w.ne)/rep;l=np.sqrt(q);d=1-np.bincount(w.te.ravel(),th.ravel(),w.ne)/2/np.pi
    R=np.zeros(w.nv);dd=np.where(su,d,0);np.add.at(R,w.E[:,0],l*dd/2);np.add.at(R,w.E[:,1],l*dd/2);v=np.bincount(w.cell,vol,w.nc)/V0;ar=np.sqrt(A16(Q[:,3:]))/4;A=np.bincount(w.face,ar,w.nf)/2/AF
    m=np.array([np.log(Q[a]/Q[b]) for a,b in mt]);o=dict(Q=Q,th=th,d=d,l=l,R=R[vk],v=v,A=A,m=m,or_=orr,good=bool((orr*s0>1e-7).all() and v.min()>LO and v.max()<HI),det=det)
    if jac:
        n=nt;h=1e-30;W=[]
        for k in range(6):
            PQ=Q.astype(complex).copy();PQ[:,k]*=1+1j*h;t2,v2,d2=w.tet(PQ);W.append((t2.imag/h,v2.imag/h,d2.imag/h/det,np.sqrt(A16(PQ[:,3:])).imag/h/4))
        # dQ/dX sparse: rows t*6+j (log)
        ro,co,va=[],[],[]
        for j,(a,b) in enumerate(PR):
            D=2*(P[:,a]-P[:,b])/Q[:,[j]]
            for i in range(3): ro+=[np.arange(n)*6+j]*2;co+=[G[:,a]*3+i,G[:,b]*3+i];va+=[D[:,i],-D[:,i]]
        DQ=sp.csr_matrix((np.concatenate(va),(np.concatenate(ro),np.concatenate(co))),(n*6,w.nc*45))
        T=np.arange(n);ro,co,va=[],[],[]
        for j in range(6):
            e=w.te[:,j];s=su[e]
            for z in (0,1):
                vv=w.E[e,z];
                for k in range(6): ro.append(vix[vv[s]]);co.append((T*6+k)[s]);va.append((-l[e]*W[k][0][:,j]/4/np.pi)[s])
                ro.append(vix[vv[s]]);co.append((T*6+j)[s]);va.append((d[e]/2*Q[:,j]/rep[e]/2/l[e])[s])
        JR=sp.csr_matrix((np.concatenate(va),(np.concatenate(ro),np.concatenate(co))),(nR,n*6))
        kk=np.concatenate([T*6+k for k in range(6)]);JA=sp.csr_matrix((np.concatenate([W[k][3] for k in range(6)])/2/AF,(np.tile(w.face,6),kk)),(w.nf,n*6));Jv=sp.csr_matrix((np.concatenate([W[k][1] for k in range(6)])/V0,(np.tile(w.cell,6),kk)),(w.nc,n*6))
        M=len(mt);JM=sp.csr_matrix((np.r_[np.ones(M),-np.ones(M)],(np.r_[np.arange(M),np.arange(M)],[a[0]*6+a[1] for a,b in mt]+[b[0]*6+b[1] for a,b in mt])),(M,n*6))
        F=sp.diags(free.astype(float));o['J']=(sp.vstack([JR,JA,JM])@DQ@F).tocsr();b=3*np.log(Q.mean(1))-np.log(det);e=np.exp(b-2);gb=np.zeros(n*6)
        for k in range(6): gb[T*6+k]=(1+e)*(3*Q[:,k]/Q.mean(1)/6-W[k][2])
        gb+=Jv.T@(1.5*(1/(HI-v)-1/(v-LO)));o['g']=(DQ@F).T@gb;o['f']=(b+e).sum()-1.5*(np.log(HI-v)+np.log(v-LO)).sum();o['b']=b
    return o
s0=1.;P=X0.reshape(-1,3)[G];s0=np.sign(np.einsum('ij,ij->i',np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0]),P[:,3]-P[:,0]))
FIT=[1]
rr=lambda o,s:np.concatenate([(o['R']-s*R0)*(0 if FIT[0] else 1),o['A']-1,o['m']])
def sol(J,r,lam):
    S=(J@J.T).tocsc();sc=S.diagonal().mean();return J.T@sl_.splu(S+(lam*sc+1e-12)*sp.identity(S.shape[0],format='csc')).solve(r)
def rest(X,o,s,n=30):
    r=rr(o,s);e=np.linalg.norm(r);nu=1.
    for it in range(n):
        if abs(r).max()<1e-11: return X,o,True
        hit=False
        for _ in range(9):
            dx=-sol(o['J'],r,nu*min(1e-2,e*e));
            if abs(dx).max()<.4:
                Y=X+dx.reshape(X.shape);o2=ev(Y,False)
                if o2['good']:
                    r2=rr(o2,s);e2=np.linalg.norm(r2)
                    if e2<.97*e: hit=True;break
            nu*=8
        if not hit: return X,o,False
        X=Y;o=ev(X);r,e=r2,e2;nu=max(nu/20,1e-3)
    return X,o,False
def rel(X,o,s,n,L):
    for _ in range(n):
        J=o['J'];g=o['g'];t=-(g-sol(J,J@g,1e-10));t*=L/abs(t).max();Y=X+t.reshape(X.shape);o2=ev(Y);acc=False
        if o2['good']:
            Y,o2,k=rest(Y,o2,s,8)
            if k and o2['f']<o['f']: X,o=Y,o2;L=min(1.6*L,.2);acc=True
        if not acc: L/=3
        if L<1e-5: break
    return X,o,L
n=np.random.default_rng(seed).normal(size=X0.shape);n[frz]=0;t0=time.time();o=ev(X0);assert o['good'];print('start: matching %.1e faces %.1e total bend %.3f'%(abs(o['m']).max(),abs(o['A']-1).max(),o['R'].sum()));R0=o['R'].copy()
if '-c' in sys.argv:
    X=X0+.01*n;o=ev(X);h=1e-6;u=np.random.default_rng(5).normal(size=X.shape);u[frz]=0;a=ev(X+h*u);b=ev(X-h*u);print('derivative check %.1e  barrier %.1e'%(abs((rr(a,0)-rr(b,0))/2/h-o['J']@u.ravel()).max(),abs((a['f']-b['f'])/2/h-o['g']@u.ravel())));sys.exit()
X=X0+sg*n;o=ev(X)
J_=ev
def ev(X,jac=True):
    o=J_(X,jac)
    if jac and FIT[0]: o['J']=sp.diags(np.r_[np.zeros(nR),np.ones(w.nf+len(mt))])@o['J'];o['J']=o['J'].tocsr()
    return o
o=ev(X);X,o,k=rest(X,o,1.,60);print('fit only',k,'%.1e'%abs(rr(o,1.)).max(),'total bend %.3f'%o['R'].sum(),'bend',o['d'].min(),o['d'].max());assert k;FIT[0]=0;R0=o['R'].copy();o=ev(X);print('fitted',k,'%.1e'%abs(rr(o,1.)).max(),flush=True);assert k;s=1.;ds=.03;L=.02;X,o,L=rel(X,o,s,6,L)
while s>0 and time.time()-t0<tm:
    s2=max(0,s-ds);Y,o2,k=rest(X,o,s2)
    if k: X,o,s=Y,o2,s2;ds*=1.5
    else: ds/=3
    X,o,L=rel(X,o,s,4 if k else 8,max(L,.003));q=o['d'];print('   s %.4f %s ds %.2g worst shape %.1e L %.1e bend %.2f..%.2f vol %.2f..%.2f total %.3f %.0fs'%(s,'ok' if k else 'no',ds,np.exp(-o['b'].max()),L,q.min(),q.max(),o['v'].min(),o['v'].max(),o['v'].sum(),time.time()-t0),flush=True)
    if ds<1e-5: break
q=o['d'];print('END s',s,'error %.1e'%abs(rr(o,s)).max(),'inside cells %.1e'%abs(q[~su]).max(),'face diagonals %.3f'%abs(q[w.kind==1]).max(),'cage edges %.3f'%abs(q[w.kind==2]).max(),'total volume %.3f'%o['v'].sum(),'frozen moved %.1e'%abs((X-X0)[frz]).max(initial=0));np.save('p_%d_%g_%d.npy'%(kf,sg,seed),X)
