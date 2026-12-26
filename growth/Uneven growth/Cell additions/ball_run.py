from admit import *
from scipy.optimize import minimize
def launch(m,mode):
    if mode=='inherited':return 2*m.q, np.ones(4)
    f=prepare(m)
    if mode=='two':
        def param(y):return np.array([y[0],y[1],y[1],y[0]])
        sol=least_squares(lambda y:f(param(y))[2],[110,10],xtol=1e-14,gtol=1e-14,ftol=1e-14)
        return f(param(sol.x))[0],param(sol.x)
    def norm(x):return np.array([8,4,4,2])@((x-1)**2)/18
    sols=[]
    for seed in ([48,24,.13,66],[112,9,9,112],[50.,20,1,70]):
        sol=minimize(norm,seed,method='SLSQP',constraints=[dict(type='eq',fun=lambda x:f(x)[2]),
            dict(type='ineq',fun=lambda x:f(x)[1]-.001)],options={'ftol':1.e-10,'maxiter':500})
        if max(abs(f(sol.x)[2]))<1.e-7 and min(f(sol.x)[1])>=-1.e-7:sols.append(sol)
    x=min(sols,key=lambda o:o.fun).x
    return f(x)[0],x
def run(kind,mode,step,horizon=.1):
    m=Mesh(4,kind,.25)
    p,x=launch(m,mode);q=m.q.copy()
    y=np.array([q,p])
    def rhs(y):return np.array([y[1],m.compute(*y)])
    start=m.compute(*y,True)
    if mode!='inherited':assert start['vacuumError']<1.e-6 and abs(start['energy'])<1.e-9
    t=0.;rows=[];reason='duration'
    for j in range(401):
        z=m.compute(*y,True)
        rows.append(dict(kind=kind,mode=mode,cap=step,t=t,**z))
        if z['minGram']<start['minGram']*.01:reason='small eigenvalue';break
        if z['Hmax']>1.e4 or z['Hmin']<-1.e4:reason='rate limit';break
        if t>=horizon-1.e-12:break
        a=rhs(y)
        dt=min(step,horizon-t,.035/max(abs(y[1]/y[0])),.04/np.sqrt(max(abs(a[1]/y[0]))))
        if dt<1.e-9:reason='step limit';break
        try:
            b=rhs(y+dt/2*a);c=rhs(y+dt/2*b);d=rhs(y+dt*c)
            yn=y+(a+2*b+2*c+d)*(dt/6)
            m.compute(*yn,True)
        except (ValueError,np.linalg.LinAlgError,RuntimeError):reason='degenerate step';break
        y=yn;t+=dt
    else:reason='step budget'
    print(kind,mode,step,x,reason,'first,last',flush=True)
    for s in (rows[0],rows[-1]):
        print(*[format(s[i],'.6g') for i in ('t','volume','patch','maxDef','Hmin','Hmax','vacuumError','energy','minGram')],flush=True)
    return rows
if __name__=='__main__':
    with open(here/'ball_checked.csv','x',newline='') as f:
        w=None
        for kind,mode in [('old','inherited'),('split','inherited'),('copy','inherited'),('copy','slow'),('copy','two')]:
            for dt in ([.005] if kind!='copy' else [.0002,.0001]):
                rows=run(kind,mode,dt)
                if w is None:
                    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader()
                w.writerows(rows);f.flush()
