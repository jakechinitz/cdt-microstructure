import numpy as np,sys,time
from z import *
V0=8/3/3**.5;AF=6**.5;LO,HI=.429,1.135
def regular(w):  # every cell the ordinary cage; lengths by role
    from collections import Counter
    ro={}
    for c in range(w.nc):
        k=Counter()
        t=w.T[w.cell==c];fs=defaultdict(set)
        for a in t:
            for p in a[2:]: fs[p].add(a[1])
        for p in fs: ro[c,p]=len(fs[p])
    return ro
def lens(w,tab):
    ro=regular(w);ci={v:i for i,v in enumerate(w.cs)};fsx=set(w.fs);q=np.zeros(w.ne)
    for i,(a,b) in enumerate(w.E):
        if a in ci or b in ci:
            c,o=(a,b) if a in ci else (b,a);key='cf' if o in fsx else 'c%d'%ro[ci[c],o]
        elif a in fsx or b in fsx: key='fp'
        else: key='pp'
        q[i]=tab[key]
    return q
def resid(w,o,var,wd=0):
    r=[o['R']*3,(o['A']/AF-1)*3];J=[o['JR']*3,o['JA']/AF*3];v=o['v']/V0
    hi=v>HI;lo=v<LO;b=np.where(hi,v-HI,np.where(lo,v-LO,0));r.append(b*5);J.append(o['Jv']/V0*(hi|lo)[:,None]*5)
    if var=='B': s=w.kind==0;r.append(o['d'][s]);J.append(o['JD'][s])
    return np.concatenate(r),np.vstack(J)
def run(w,x,var,it=400,log=False,tmax=150):
    t0=time.time();o=w.ev(x)
    if not o['good']: return None
    r,J=resid(w,o,var);mu=1e-2;c=r@r
    for k in range(it):
        if c<1e-23 or time.time()-t0>tmax: break
        K=J@J.T;ok=False
        for _ in range(14):
            dx=-J.T@np.linalg.solve(K+mu*np.eye(len(K)),r);m=abs(dx).max();dx*=min(1,.3/m);o2=w.ev(x+dx,False)
            if o2['good']:
                o2=w.ev(x+dx);r2,J2=resid(w,o2,var)
                if r2@r2<c*(1-1e-7): ok=True;break
            mu*=4
        if not ok: break
        x=x+dx;o=o2;r=r2;J=J2;c=r@r;mu=max(mu/5,1e-13)
        if log and k%10==0: print('   ',k,'%.3e mu %.1e step %.2g'%(c,mu,m),flush=True)
    return x,o,c,k
def tell(w,x,o,c,k):
    d=o['d'];cg=w.kind==2;print('  steps %3d left %.1e | vertex err %.1e face err %.1e | volume %.3f..%.3f total %.2f | largest bend %.4f turn, at cage edges %.4f | sum len x bend %+.2e | smallest tet %.1e'%(k,c,abs(o['R']).max(),abs(o['A']/AF-1).max(),o['v'].min()/V0,o['v'].max()/V0,o['v'].sum()/V0,abs(d).max(),abs(d[cg]).max(),(o['l']*d).sum(),np.sqrt(o['det'].min())/6),flush=True)
def setup(i):
    sl,L=slices();w0=W(sl[0]);ro=regular(w0);tab={};ci={v:j for j,v in enumerate(w0.cs)};fsx=set(w0.fs)
    for (a,b),(na,nb_) in zip(w0.E,w0.keys):
        if a in ci or b in ci: c,o=(a,b) if a in ci else (b,a);k='cf' if o in fsx else 'c%d'%ro[ci[c],o]
        elif a in fsx or b in fsx:k='fp'
        else:k='pp'
        tab.setdefault(k,set()).add(round(float(L[na,nb_]),9))
    assert all(len(v)==1 for v in tab.values()),tab
    tab={'cf':.25,'c2':4/3,'c3':1.,'fp':11/12,'pp':1.};w=W(sl[i]);return w,np.log(lens(w,tab)),tab
if __name__=='__main__':
    i=int(sys.argv[1]);var=sys.argv[2];w,x0,tab=setup(i);print(tab);o=w.ev(x0);print('start: total bend %.4f good %s'%(o['l']@o['d'],o['good']))
    for sg,seed in [(float(a),int(b)) for a,b in (s.split(':') for s in sys.argv[3:])]:
        rng=np.random.default_rng(seed);x=x0+sg*rng.normal(size=w.ne);t=time.time();R=run(w,x,var,log=len(sys.argv)==4)
        if R is None: print(' start not a real shape',sg,seed);continue
        print(' spread %g seed %d, %.0fs'%(sg,seed,time.time()-t));tell(w,*R);np.save('sol_%d%s_%g_%d.npy'%(i,var,sg,seed),R[0])
