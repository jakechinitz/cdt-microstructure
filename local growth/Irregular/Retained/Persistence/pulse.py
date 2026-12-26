from pathlib import Path
import sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent))
from wire import *
settings=(14,0,131072)
times=[0,.35,.53,.75,1.03,1.05,1.4]
steps=[100,190,194,199,17,196]
def out(label):
    path=folder/datetime.now().strftime(label+'_%Y%m%d_%H%M%S_%f')
    path.mkdir();print(path.name,flush=True);return path
scale_data=json.loads((home/'gravity_20261226_120159_986117'/'metric.json').read_text())['scales']
def scale(t):return np.interp(t,np.arange(106)*.01,scale_data)
@njit(parallel=True)
def read(q,p,adj,W,vol,factor):
    K=V=Q=B=peak=P=0.
    for i in prange(len(q)):
        x=q[i];v=vol[i];K+=v*p[i]**2;Q+=v*x*x;P+=v*p[i];peak=max(peak,abs(x))
        s=e=0.
        for j in range(4):
            r=x-q[adj[i,j]]
            s+=W[i,j]*r
            e+=W[i,j]*r*r
        V+=.5*factor[i]*v*e;B+=v*(factor[i]*s)**2
    return K,V,Q,B,peak,P
def sample(g,z,t,h):
    a=scale(t)
    K,V,Q,B,peak,P=read(*z,g.adj,g.w,g.vol,g.factor)
    vol=2*g.n**3
    kinetic=K/(2*vol*a**3);strain=V*a/(2*vol);H=kinetic+strain
    return dict(t=t,H=H,kinetic=kinetic,strain=strain,norm=np.sqrt(Q/vol),peak=peak,mean_p=P/vol,
        shadow=H-h*h*B/(8*vol*a),freq2=B/max(V,1e-200))
def initial(g,sig):
    # Sum periodic images in the oblique basis. First fold each primitive coordinate.
    n=g.n;v=(g.pos-n//2+n/2)%n/n-.5
    q=np.zeros(len(v))
    for a in itertools.product([-1,0,1],repeat=3):
        y=(v+np.array(a))@F.T
        q+=np.exp(-np.sum(y*y,axis=1)/(2*sig**2))
    q-=q@g.vol/g.vol.sum()
    return np.array([q,np.zeros_like(q)])
def propagate(g,z,i,mult=1,relaxed=False):
    t0,t1=times[i:i+2]
    count=steps[i]*mult
    h=(t1-t0)/count
    omega=np.sqrt(2*np.max(g.factor*g.w.sum(1)))
    assert h*omega/scale(t0)<1.96
    line=np.linspace(t0,t1,count+1)
    a=scale(line);mid=scale((line[:-1]+line[1:])/2)
    t0row=sample(g,z,t0,h)
    samples=[t0row]
    # matched half kicks at observations. No extra force calls at the causal stages.
    # A synchronized momentum at an intermediate snapshot is computed in a scratch copy.
    every=max(1,count//(12 if i==5 else 4))
    for j in range(count+1):
        if j and j<count and j%every==0:
            p=z[1].copy()
            advance(z[0],p,g.adj,g.w,g.factor,h*a[j]/2,0.,False)
            samples.append(sample(g,(z[0],p),line[j],h))
            del p
        advance(*z,g.adj,g.w,g.factor,h*a[j]*(.5 if j in (0,count) else 1),h/mid[j]**3 if j<count else 0.,j<count)
    samples.append(sample(g,z,t1,h))
    assert np.isfinite(samples[-1]['H']) and samples[-1]['H']>0
    if i==5:
        drift=max(abs(r['shadow']/t0row['shadow']-1) for r in samples)
        assert drift<1e-8,drift
    return samples

def move(g,z,prep,m,ridge=4.):
    slopes=receive(g.adj,g.pos,z,g.n,ridge)
    x=z.astype(np.float32).astype(np.float64)
    base,pos,mask,N=g.anchor,g.pos,g.mask.ravel(),g.N
    del g.adj,g.w,g.vol,g.factor,g.parent,g.sub
    gc.collect()
    b=prep(m,settings)
    return b,shift(x,slopes,pos,b.pos,base,mask,b.parent,b.sub,b.n,N,b.N)
def run(o,n,rule,seed=1206,sig=.065,mult=1,tail=True,name=None,inspect=None):
    start=time.perf_counter();prep=Update(coeff());g=prep(np.zeros((n,)*3,bool),settings)
    z=initial(g,sig)
    masks=list(fronts(n,seed,rule))
    rows=[]
    for i in range(5+int(tail)):
        if rule!='fixed' and 1<=i<=4:g,z=move(g,z,prep,masks[i-1])
        samples=propagate(g,z,i,mult);r=dict(stage=i,sites=2*g.N,readings=samples)
        jump=samples[0]['H']/rows[-1]['readings'][-1]['H'] if i else 1.
        r['jump']=jump
        rows.append(r)
        print(rule,n,i,'jump %.5f E %.6g max %.5g %.1fs'%(jump,samples[-1]['H'],samples[-1]['peak'],time.perf_counter()-start),flush=True)
    data=dict(n=n,seed=seed,rule=rule,sig=sig,mult=mult,rows=rows)
    if inspect is not None:
        data['spectrum']=inspect(g,z)
    save(o/((name or rule)+'.json'),data);return data
if __name__=='__main__':
    o=out('series')
    for r in sys.argv[1:]:run(o,45,r)
