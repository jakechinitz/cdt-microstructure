from solve import *
def barrier(w,o,x):
    Q=o['q'][w.te];h=1e-30;m=Q.mean(1);n=len(Q);g=np.zeros((n,6))
    _,_,det=w.tet(Q)
    for k in range(6):
        P=Q.astype(complex).copy();P[:,k]*=1+1j*h;g[:,k]=w.tet(P)[2].imag/h/det
    b=3*np.log(m)-np.log(det);G=3*Q/m[:,None]/6-g;return b,G
def step(w,x,s,R0,var,mu,o=None):
    """one constrained Newton-like step: constraints at target s*R0, barrier weight mu"""
    o=o or w.ev(x);b,G=barrier(w,o,x);n=w.ne;H=np.eye(n)*3e-3;gr=np.zeros(n)
    M=np.zeros((len(G),n))
    for k in range(6): M[np.arange(len(G)),w.te[:,k]]+=G[:,k]
    H+=mu*M.T@M;gr+=mu*M.sum(0);v=o['v']/V0;Jv=o['Jv']/V0;a=1/(v-LO);c=1/(HI-v);H+=mu*Jv.T@((a*a+c*c)[:,None]*Jv);gr+=mu*Jv.T@(c-a)
    r=[o['R']-s*R0,o['A']/AF-1];J=[o['JR'],o['JA']/AF]
    if var=='B': k=w.kind==0;r.append(o['d'][k]);J.append(o['JD'][k])
    r=np.concatenate(r);J=np.vstack(J);m=len(r);Hi=np.linalg.inv(H);S=J@Hi@J.T;S+=np.eye(m)*1e-12*np.trace(S)/m;lam=np.linalg.solve(S,r-J@Hi@gr);dx=-Hi@(gr+J.T@lam);return dx,r,b,o
def ok(w,o): 
    v=o['v']/V0;return o['good'] and v.min()>LO and v.max()<HI
def follow(w,x,var='A',mu=.02,log=True,tmax=900,seed=0,nudge=0):
    t0=time.time();o=w.ev(x);R0=o['R'].copy();s=1.;ds=.05;rng=np.random.default_rng(seed)
    if var=='B': assert abs(o['d'][w.kind==0]).max()<1e-9
    while time.time()-t0<tmax:
        s2=max(0,s-ds);y=x.copy();oy=o;good=False
        for it in range(25):
            dx,r,b,oy=step(w,y,s2,R0,var,mu,oy);e=abs(r).max()
            if e<1e-11: good=True;break
            a=min(1,.25/abs(dx).max());
            for _ in range(12):
                o2=w.ev(y+a*dx,False)
                if ok(w,o2): break
                a/=2
            else: break
            y=y+a*dx;oy=w.ev(y)
            if a<1e-3: break
        if good: x,o,s=y,oy,s2;ds=min(.1,ds*1.5)
        else: ds/=3
        if log: print('   s %.4f %s it %d err %.1e ds %.2g smallest shape %.1e largest bend %.3f vol %.2f..%.2f'%(s,'ok' if good else 'no',it,e,ds,np.exp(-b.max()),abs(o['d']).max(),o['v'].min()/V0,o['v'].max()/V0),flush=True)
        if s==0 or ds<2e-4: break
    return x,o,s
def polish(w,x,var,steps,mu):
    o=w.ev(x)
    return x
if __name__=='__main__':
    i=int(sys.argv[1]);var=sys.argv[2];sg=float(sys.argv[3]);seed=int(sys.argv[4]);mu=float(sys.argv[5]) if len(sys.argv)>5 else .02
    w,x0,tab=setup(i);x=x0+sg*np.random.default_rng(seed).normal(size=w.ne)
    # restore faces and range first when nudged
    if sg:
        o=w.ev(x)
        for _ in range(30):
            r=o['A']/AF-1;J=o['JA']/AF
            if abs(r).max()<1e-12: break
            x=x-J.T@np.linalg.solve(J@J.T,r);o=w.ev(x)
        assert ok(w,o)
    x,o,s=follow(w,x,var,mu);print('END s',s);tell(w,x,o,0,0);np.save('c_%d%s_%g_%d_%g.npy'%(i,var,sg,seed,mu),x)
