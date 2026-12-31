"""Fixed-fit sensitivity of the local J.11 estimator to deleting one alternating volume component."""
from contrast import *
sys.path.insert(0,str(root/'match'))
import match_analysis as M
def deletion(name):
 r=read(name+'/read.json'); f=r['fit']
 _,p,_,_=M.load(name+'/profile.jsonl',0,1)
 pc,_=M.centre(p,f['half_window'])
 # Map each actual layer to its centred coordinate for this frame.
 rolls=(np.argmax(pc,1)-np.argmax(p,1))%80
 for i in range(len(p)):
    if np.any(pc[i]!=np.roll(p[i],rolls[i])):
        rolls[i]=next(k for k in range(80)if np.array_equal(pc[i],np.roll(p[i],k)))
 mean=pc.mean(0);resid=pc-mean
 def estimate(x):
    return M.k1_local(x,mean,f['i0'],f['w'],.6)[0]
 a=estimate(pc);assert abs(a/f['k1']-1)<1e-10
 def ratio(k):
    i=(rolls[:,None]+k+np.arange(8))%80
    h=(-1.)**np.arange(8)
    proj=np.zeros_like(pc)
    j=np.arange(len(pc))[:,None]
    proj[j,i]=(resid[j,i]@h)[:,None]*h[None,:]/8
    clean=pc-proj+proj.mean(0)
    assert np.max(abs(clean.sum(1)-pc.sum(1)))<1e-7 and np.max(abs(clean.mean(0)-mean))<1e-7
    return a/estimate(clean)
 return {k:ratio(k)for k in range(58,71)}
if __name__=='__main__':
 r={}
 for name in names[2:]:
    x=deletion(name);r[name]=x
    print(name,'at 58,62',x[58],x[62],'range',min(x.values()),max(x.values()))
 with open('deletion.json','x')as f:json.dump(r,f,indent=1)
