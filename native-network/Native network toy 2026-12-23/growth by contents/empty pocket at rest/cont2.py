from cont import *
def psol(S,r):
    e,V=np.linalg.eigh(S);k=e>1e-9*e[-1];return V[:,k]@((V[:,k].T@r)/e[k])
def cons(w,o,s,R0,var):
    r=[o['R']-s*R0,o['A']/AF-1];J=[o['JR'],o['JA']/AF]
    if var=='B': k=w.kind==0;r.append(o['d'][k]);J.append(o['JD'][k])
    return np.concatenate(r),np.vstack(J)
def bval(w,o,x,mu=.05):
    b,G=barrier(w,o,x);v=o['v']/V0;g=np.zeros(w.ne);e=np.exp(b-2) # strong only for poor shapes
    for k in range(6): np.add.at(g,w.te[:,k],(1+e)*G[:,k])
    g+=30*(o['Jv']/V0).T@(1/(HI-v)-1/(v-LO))*.05
    return (b+e).sum()-1.5*(np.log(HI-v)+np.log(v-LO)).sum(),g,b
def restore(w,x,s,R0,var,n=30):
    o=w.ev(x);r,J=cons(w,o,s,R0,var);e=np.linalg.norm(r);nu=1.
    for it in range(n):
        if abs(r).max()<1e-11: return x,o,True
        S=J@J.T;sc=np.trace(S)/len(S);hit=False
        for _ in range(9):
            lam=nu*min(1e-2,e*e+1e-13)*sc;dx=-J.T@np.linalg.solve(S+lam*np.eye(len(S)),r);m=abs(dx).max()
            if m<.5:
                o2=w.ev(x+dx,False)
                if ok(w,o2):
                    q=[o2['R']-s*R0,o2['A']/AF-1]
                    if var=='B': q.append(o2['d'][w.kind==0])
                    e2=np.linalg.norm(np.concatenate(q))
                    if e2<e*.97: hit=True;break
            nu*=8
        if not hit: return x,o,False
        x=x+dx;o=w.ev(x);r,J=cons(w,o,s,R0,var);e=np.linalg.norm(r);nu=max(nu/20,1e-3)
    return x,o,False
def relax(w,x,o,s,R0,var,n,L):
    f,g,b=bval(w,o,x)
    for _ in range(n):
        r,J=cons(w,o,s,R0,var);S=J@J.T;t=-(g-J.T@psol(S,J@g));t*=L/abs(t).max()
        y,o2,k=(restore(w,x+t,s,R0,var,6) if ok(w,w.ev(x+t,False)) else (x,o,False));acc=False
        if k and ok(w,o2):
            f2,g2,b2=bval(w,o2,y)
            if f2<f: x,o,f,g,b=y,o2,f2,g2,b2;L=min(L*1.6,.2);acc=True
        if not acc: L/=3
        if L<1e-5: break
    return x,o,b,L
def follow(w,x,var='A',log=True,tmax=600):
    t0=time.time();o=w.ev(x);R0=o['R'].copy();s=1.;ds=.03;L=.03
    x,o,b,L=relax(w,x,o,s,R0,var,8,L)
    while time.time()-t0<tmax and s>0:
        s2=0 if s-ds<1e-3 and s-ds<=0 else max(0,s-ds);y,o2,k=restore(w,x,s2,R0,var);k=k and ok(w,o2)
        if k: x,o,s=y,o2,s2;ds*=1.5;x,o,b,L=relax(w,x,o,s,R0,var,4,max(L,.003))
        else: ds/=3;x,o,b,L=relax(w,x,o,s,R0,var,6,max(L,.003))
        if log: print('   s %.4f %s ds %.2g worst shape %.1e L %.1e largest bend %.3f (cage edges %.3f) vol %.2f..%.2f total %.2f'%(s,'ok' if k else 'no',ds,np.exp(-b.max()),L,abs(o['d']).max(),abs(o['d'][w.kind==2]).max(),o['v'].min()/V0,o['v'].max()/V0,o['v'].sum()/V0),flush=True)
        if ds<1e-5: break
    return x,o,s,b
def faces(w,x):
    o=w.ev(x)
    for _ in range(30):
        r=o['A']/AF-1;J=o['JA']/AF
        if abs(r).max()<1e-13: break
        x=x-J.T@psol(J@J.T,r);o=w.ev(x)
    assert ok(w,o);return x
def flatcells(w,x):  # faces full and every cell's inside flat, balance not asked yet
    o=w.ev(x);k=w.kind==0
    for it in range(60):
        r=np.concatenate([o['A']/AF-1,o['d'][k]]);J=np.vstack([o['JA']/AF,o['JD'][k]]);e=np.linalg.norm(r)
        if abs(r).max()<1e-13: break
        S=J@J.T;dx=-J.T@np.linalg.solve(S+min(1e-3,e*e+1e-14)*np.eye(len(S)),r);x=x+dx;o=w.ev(x)
    print('flat cells: error %.1e steps %d'%(e,it));assert ok(w,o);return x
if __name__=='__main__':
    i=int(sys.argv[1]);var=sys.argv[2];sg=float(sys.argv[3]);seed=int(sys.argv[4]);w,x0,tab=setup(i);x=faces(w,x0+sg*np.random.default_rng(seed).normal(size=w.ne))
    x,o,s,b=follow(w,x,var,tmax=float(sys.argv[5]) if len(sys.argv)>5 else 600);print('END s',s,'worst shape %.1e'%np.exp(-b.max()));tell(w,x,o,0,0);np.save('d_%d%s_%g_%d.npy'%(i,var,sg,seed),x)
