from drive import *
def job(a):
    s,r,fr=a;rng=np.random.default_rng(s);f=1+.3*rng.uniform(-1,1,5) if s else np.ones(5);e,w=pred(f,r);g=e/2 if not fr else 1.;W=max(w) if not fr else 2*np.sqrt(1-r*r)
    q=-r*(e if not fr else 2.);sz=4/(W/g)**2*10;K=int(min(1100,max(200,8*sz)));B=K-1 if K<=330 else (90 if K<=700 else 50)
    x=one([K,B,q,3.5/W,.4 if W>.7 else .3/W*.7,s if fr else 0,.3]+list(f));return s,r,fr,W,w,e,float(x[1]),x[3],x[5],x[7],f
J=[(s,r,0) for r in (.85,.93) for s in (1,2,3,4,5,6)]+[(s,r,1) for r in (.85,.93) for s in (1,2,3)]+[(s,.97,0) for s in (1,2,3,4)]+[(1,.97,1)]
with ThreadPoolExecutor(2) as p:
    for s,r,fr,W,w,e,x,sz,sp,lo,f in p.map(job,J): print('%s seed %d q/edge %.2f edge %.3f | rate %.3f predicted %.3f ratio %.2f (channels together %.3f, alone %.3f) | size %s split %s lost %s | f %s %.0fs'%('FROZEN' if fr else 'local ',s,r,e if not fr else 2,x,W,x/W,w[0],w[1],sz,sp,lo,np.round(f,2).tolist() if not fr else '',time.time()-t0),flush=True)
