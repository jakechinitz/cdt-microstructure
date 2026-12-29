# FOLLOW-UP, added after seeing the first result. Six fattest neighbouring sheets, ln m, smooth curve (quadratic) removed.
# Alternation = |sum (-1)^j residual|. Rank against the same leftovers in random order (then refitted). No stuttering: average rank 0.50. Stuttering: well above.
import sys,glob,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from stutter import *
x=np.arange(6)-2.5;X=np.stack([np.ones(6),x,x*x],1);H=np.eye(6)-X@np.linalg.pinv(X);s=np.array([1,-1]*3);g=np.random.default_rng(0)
PM=np.array([g.permutation(6) for _ in range(300)])
for arg in sys.argv[2:]:
    F=list(frames(sorted(glob.glob(arg+'_*.bin'))));F=F[int(len(F)*float(sys.argv[1])):];F=F[::max(1,len(F)//250)];R=[];S=[]
    for _,a in F:
        m,f,d=one(a);w=[np.roll(m,-j)[:6].sum() for j in range(10)];v=np.roll(m,-int(np.argmax(w)))[:6]
        if v.min()<=0:continue
        r=H@np.log(v);z=abs(r@s);q=abs((r[PM]@H)@s);R.append(np.mean(q<z)+.5*np.mean(q==z));S.append(z/6)
    print('%-12s frames %3d | alternation rank %.2f +- %.2f | typical alternation size %.0f%%'%(arg.split('/')[-1],len(R),np.mean(R),np.std(R)*(act(R)/len(R))**.5,100*np.mean(S)),flush=True)
