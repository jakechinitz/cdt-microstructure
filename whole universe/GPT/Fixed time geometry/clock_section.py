from analysis_fixed import *
import scipy.sparse as sp, tempfile
from itertools import combinations as C
sys.path.insert(0,str(Path(tempfile.gettempdir())/'SolFixedClock_20261226'))
import clarabel as cb
def mesh(stem):
 rows=np.loadtxt(stem+'.txt',dtype=int)
 f=np.c_[np.zeros(len(rows),int),np.loadtxt(stem+'.wind',dtype=int)]
 vertices,p=np.unique(rows[:,:5],return_inverse=True);p=p.reshape(-1,5)
 q=rows[:,5:];sg=np.zeros((len(p),5,5),dtype=int)
 for a,(i,j) in enumerate(C(range(5),2)):
  sg[:,i,j]=q[:,a];sg[:,j,i]=-q[:,a]
 D=1.-2.*(sg!=0);D[:,range(5),range(5)]=0
 G=(D[:,0,1:,None]+D[:,0,None,1:]-D[:,1:,1:])/2
 H=np.linalg.inv(G)
 assert (np.sum(np.linalg.eigvalsh(G)<0,axis=1)==1).all()
 return p,sg,f,G,H
def solve(stem,mode='plain'):
 p,sg,f,G,H=mesh(stem);n=len(p);v=p.max()+1
 # Average timelike edge tangent, normalized using the Lorentzian Gram matrix.
 a=sg.sum(1)[:,1:].astype(float)
 a/=np.sqrt(-np.einsum('ni,nij,nj->n',a,G,a))[:,None]
 e,Q=np.linalg.eigh(H+a[:,:,None]*a[:,None,:])
 assert np.max(abs(e[:,0]))<1e-8 and e[:,1:].min()>0
 B=(Q[:,:,1:]*np.sqrt(e[:,None,1:])).transpose(0,2,1)
 L=np.concatenate((a[:,None,:],B),axis=1)
 # For t = wind + vertex potential, impose L grad(t) - (margin,0,0,0) in Q4.
 L5=np.concatenate((-L.sum(axis=2,keepdims=True),L),axis=2)
 M=sp.coo_matrix((L5.ravel(),(np.arange(4*n).repeat(5),np.repeat(p,4,axis=0).ravel())),shape=(4*n,v)).tocsc()[:,1:]
 A=sp.hstack((-M,sp.csc_matrix(np.tile([1.,0,0,0],n)[:,None])),format='csc')
 b=np.einsum('nij,nj->ni',L5,f).ravel()
 P=sp.csc_matrix((v,v));c=np.zeros(v);c[-1]=-1.
 s=cb.DefaultSettings();s.verbose=False;s.max_threads=1;s.max_iter=90
 cones=[cb.SecondOrderConeT(4) for i in range(n)]
 if mode=='alt':
  t0=np.load(stem+'_time.npy')
  gg=t0[:,1:]-t0[:,0,None]
  margin=((gg*a).sum(1)-np.linalg.norm(np.einsum('nij,nj->ni',B,gg),axis=1)).min()
  # Set the safety margin directly in the cones. Fit oriented edge increments.
  b[::4]-=.5*margin
  A=A[:,:-1].tocsc()
  i,j=np.triu_indices(5,1)
  nr=n*10
  cols=np.stack((p[:,i],p[:,j]),axis=-1).reshape(-1)
  E=sp.coo_matrix((np.tile([-1.,1.],nr),(np.arange(nr).repeat(2),cols)),shape=(nr,v)).tocsc()[:,1:]
  rhs=(sg[:,i,j]/10-(f[:,j]-f[:,i])).ravel()
  P=sp.triu(E.T@E).tocsc()
  c=-E.T@rhs
 sol=cb.DefaultSolver(P,c,A,b,cones,s).solve()
 u=np.r_[0.,np.array(sol.x)[:v-1]]
 t=u[p]+f;g=t[:,1:]-t[:,0,None]
 rate=-np.einsum('ni,nij,nj->n',g,H,g)
 gap=(g*a).sum(1)-np.linalg.norm(np.einsum('nij,nj->ni',B,g),axis=1)
 dt=t[:,None,:]-t[:,:,None]
 arrow=np.min(dt[sg==1])
 z=dict(stem=stem,N4=n,N0=v,solver=str(sol.status),lower=float(gap.min()),upper=float(-sol.obj_val_dual),rate2min=float(rate.min()),minarrow=float(arrow),ok=bool(gap.min()>1e-7 and arrow>0 and rate.min()>0))
 if z['ok']:
  if mode=='alt':
   assert gap.min()>=.5*margin-1e-7
   z['upper']=None
  with open(stem+('_alt.npy' if mode=='alt' else '_time.npy'),'xb') as fp:np.save(fp,t)
 print(stem,z['solver'],round(z['lower'],7),z['ok'],flush=True)
 return z
if __name__=='__main__':
 out=[]
 for name in sys.argv[2:]:
  out.append(solve(name))
 save(sys.argv[1]+'.csv',out)
