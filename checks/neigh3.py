from neigh2 import *
from loops import *
from channels import Ks,pack,b,DD
print('1b. jagged start: every other plane larger by 1 part in 1000, even space, H=1, time 1')
for n,tau,mu in ((8,.05,.2),(16,.025,.1),(32,.0125,.05)):
    for kick in (1e-3,1e-6):
        try:
            t,o,W,X,r0=run(n,3.2,0.,0.,tau,int(1/tau),mu,kick=kick);al=lambda s:abs(np.sum(o[s][:n]*(-1.)**np.arange(n)))/np.sum(o[s][:n])
            print('   planes %d start %.0e: jaggedness at time 0.25 0.5 0.75 1: '%(n,kick),['%.1e'%al(min(int(round(q/tau)),len(o)-1)) for q in (.25,.5,.75,1)],'reached %.2f'%t[-1])
        except Exception as e:print('   planes',n,kick,'failed',str(e)[:80])
print('2. the weight, imaginary time. each event gets its own size 1+phi, all lengths follow. gain in S per event / (smallest triangle * phi^2)')
E,g=metric(1/3,True);T=pack(g);A11=.5*np.sqrt(area2(1,2,g));l2=np.array([bit(m)@g@bit(m) for m in SUB])
def gain(q):
    q=np.atleast_2d(q);k=Ks(T,q);s=l2*(1+np.exp(1j*q@np.array([bit(m) for m in SUB]).T));return .5*np.einsum('ni,nij,nj->n',s.conj(),k,s).real/A11
for nm,q in (('neighbours alternate along one link',(np.pi,0,0,0)),('alternate along every link',(np.pi,)*4),('alternate in space only',(np.pi,-np.pi,0,0)),('smooth wave 0.2',(.2,.05,-.1,-.15)),('smooth wave 0.1',(.1,.025,-.05,-.075))):
    v=float(gain(np.array(q,float))[0]);print('   %-38s %.3f   ln weight at N channels: %.3f * N * phi^2'%(nm,v,b*v))
rng=np.random.default_rng(1);q=rng.uniform(-np.pi,np.pi,(20000,4));v=gain(q);print('   20,000 random patterns: smallest %.3f largest %.2f mean %.2f  (positive = unequal sizes are favoured)'%(v.min(),v.max(),v.mean()),' mean ln weight %.2f * N * phi^2'%(b*v.mean()))
