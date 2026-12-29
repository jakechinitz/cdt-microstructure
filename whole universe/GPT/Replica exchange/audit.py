from driver import *
import numpy as np,struct,itertools
sys.path.append(str(src))
import degree,inspect
f=inspect.getsource(degree.degree).replace('def degree','def bins').replace('    return p','''    assert p==10
    return np.bincount(np.array(list(h.values()))%p,minlength=p)''')
env=dict(vars(degree),np=np);exec(f,env);bins=env['bins']
def amp(b):return abs(np.fft.fft(b)[1])/sum(b)
def bias(j,a):
    return 0. if j==2 else ((a-[.05,.21,0.,.45,.61][j])**2)/(2*.105**2)
def finite():
    # Nonuniform reversible proposal, metropolized separately in each slot.
    p=np.array([.1,.3,.6]);a=np.array([.12,.32,.55]);T=np.tile(p,(3,1))*.6+.4*np.eye(3)
    J=np.tile(p,(3,1))*.8+.2*np.eye(3)
    K=np.linalg.matrix_power(T@J@T,5)
    u=np.array([[bias(j,z) for z in a] for j in range(5)])
    P=p[None,:]*np.exp(-u);P/=P.sum(axis=1,keepdims=True)
    kernels=[]
    for s in range(5):
        H=K*np.minimum(1.,np.exp(u[s,:,None]-u[s,None,:]))
        H+=np.diag(1-H.sum(axis=1));kernels.append(H)
        assert np.max(abs(H*P[s,:,None]-H.T*P[s,None,:]))<1e-13
    states=list(itertools.product(range(3),repeat=5));idx={x:i for i,x in enumerate(states)}
    joint=np.array([math.prod(P[i,v] for i,v in enumerate(x)) for x in states])
    op=kernels[0]
    for k in kernels[1:]:op=np.kron(op,k)
    bad=0.
    for j in range(4):
        H=np.zeros_like(op);wrong=np.zeros_like(op)
        for i,x in enumerate(states):
            y=list(x);y[j],y[j+1]=y[j+1],y[j];k=idx[tuple(y)]
            z=u[j,x[j]]+u[j+1,x[j+1]]-u[j,y[j]]-u[j+1,y[j+1]]
            for mat,r in [(H,z),(wrong,-z)]:
                t=min(1.,math.exp(r));mat[i,k]=t;mat[i,i]+=1-t
        bad=max(bad,abs(joint@wrong-joint).sum()/2)
        op=op@H
    err=abs(joint@op-joint).sum()/2
    assert err<1.e-12 and bad>.01 and np.allclose(P[2],p)
    print('stationary TV and reversed-sign control',err,bad)
def rows(n,s):return list(csv.DictReader(open(n+'.'+s)))
def audit(n):
    fr=rows(n,'frames');lo=rows(n,'local');sw=rows(n,'swaps')
    assert len(lo)==len(fr)-5 and len(sw)*5==len(lo)*2
    who=list(range(5));a=np.array([float(x['A']) for x in fr[:5]])
    def decision(x,z):
        assert abs(float(x['logratio'])-z)<1e-10
        ok=float(x['u'])<min(1.,math.exp(z));assert ok==bool(int(x['take']))
        return ok
    with open(n+'.bin','rb') as stream:
        for t in range(len(fr)//5):
            if t:
                for j in range(5):
                    r=lo[5*(t-1)+j];w=who[j]
                    assert (t,j,w)==tuple(map(int,[r['round'],r['slot'],r['walker']]))
                    b=float(r['trial']);assert a[w]==float(r['old'])
                    if decision(r,bias(j,a[w])-bias(j,b)):a[w]=b
                    elif j==2:raise AssertionError
                for i,j in enumerate(range((t-1)%2,4,2)):
                    r=sw[(t-1)*2+i];x,y=who[j:j+2]
                    assert (t,j,x,y,a[x],a[y])==tuple(float(r[k]) for k in ['round','left','x','y','a','b'])
                    z=sum(bias(k,a[who[k]])-bias(k,a[who[2*j+1-k]]) for k in [j,j+1])
                    if decision(r,z):who[j],who[j+1]=y,x
            for j,w in enumerate(who):
                r=fr[5*t+j];b=[int(r['b'+str(i)]) for i in range(10)]
                assert (t,j,w,a[w])==tuple(float(r[k]) for k in ['round','slot','walker','A'])
                assert sum(b)==int(r['m']) and abs(amp(b)-a[w])<1e-11
                if j==2 and t and not t%2:
                    k,N=struct.unpack('<ii',stream.read(8));assert k==10*t and N==sum(b)
                    d=list(struct.iter_unpack('<15h',stream.read(30*N)))
                    assert list(bins(d))==b
        assert not stream.read(1)
    print(n,'verified',len(lo),len(sw),flush=True)
if __name__=='__main__':
    if 'test' in sys.argv:finite();audit('pilot')
    else:
        for n in names:audit(n)
