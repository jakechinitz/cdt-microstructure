src=open('size.py').read();a,b=src.split("for s in (.03",1)
import sys
def go(dx,lo,hi,T,ss,dt=.5):
    s=a.replace("dx=.2;L=np.arange(20,110,dx)","dx=%g;L=np.arange(%g,%g,dx)"%(dx,lo,hi)).replace("dt=.5","dt=%g"%dt).replace("def run(U,T=60)","def run(U,T=%g)"%T).replace("np.exp(H*60)","np.exp(H*%g)"%T)
    g={};exec(s,g);np=g['np'];L=g['L'];A=g['A'];print('  grid %g, sizes %g-%g, time %g, tick %g'%(dx,lo,hi,T,dt))
    for q in ss:
        d=np.exp(q*g['lam']*(L**3-L.mean()**3)*dt/2);K=d[:,None]*A*d;U,sv,Vh=np.linalg.svd(K);m,sp,l=g['run'](U@Vh);d2=d**2;m2,_,l2=g['run'](K/d2);print('   ways factor %5.1f x price, contrast across sizes e^%.0f | global: size %.2f (%+.2f%%) spread %.2f total %.4f | local: %+.1f%%, ln total %+.1f'%(q,np.log(sv[0]/sv[-1]),m,100*(m/g['m0']-1),sp,np.exp(l),100*(m2/g['m0']-1),l2),flush=True)
go(.1,20,110,60,())
go(.1,34,64,25,(1,10,40,80))
go(.1,34,64,25,(10,40),1/3)
