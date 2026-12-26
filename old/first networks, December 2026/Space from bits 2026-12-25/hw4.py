import numpy as np,sys,subprocess,os
from rule import S,d
MODE=int(sys.argv[8])
def modes(q,n):  # inputs pattern a: next inputs = D S a ; eigenvectors
    ph=2*np.pi*np.array(list(q)+[0.])/n;D=np.diag(np.exp(-1j*ph));w,U=np.linalg.eig(D@S);e=np.angle(w*np.exp(1j*ph.mean()));o=np.argsort(e);return e[o],U[:,o]
def kv(Q):
    F=np.concatenate([Q,np.zeros(Q.shape[:-1]+(1,))],-1);F-=F.mean(-1,keepdims=True);return F
def run(L,T,b,seed,want,qs,tag,lim=20,pad=6):
    fn='w_%s'%tag
    with open(fn+'.in','w') as f:
        f.write('%d\n'%len(qs)+' '.join('%.10f %.10f'%(z.real,z.imag) for z in S.ravel())+'\n')
        for q in qs:
            e,U=modes(q,L);i=np.argsort(abs(e))[:2];i=i[np.argmax(e[i])];a=U[:,i]/np.linalg.norm(U[:,i]);f.write('%d %d %d '%tuple(q)+' '.join('%.10f %.10f'%(z.real,z.imag) for z in a)+'\n')
    r=subprocess.run(['./hwave3',str(L),str(T),str(b),str(seed),str(lim),str(pad),fn,str(want),fn+'.in',str(MODE)],capture_output=True,text=True);print(r.stdout.strip(),flush=True)
    if r.returncode:return
    h=float(r.stdout.split('rate h ')[1].split(',')[0]);B=open(fn,'rb').read();n,nm=np.frombuffer(B[:8],np.int32);F=np.frombuffer(B[8:],np.complex64).reshape(nm,n,n,n,4);os.remove(fn)
    fr=np.fft.fftfreq(n,1/n);Q=np.stack(np.meshgrid(fr,fr,fr,indexing='ij'),-1);# shift to shortest vector of the web
    best=None
    for s0 in np.ndindex(3,3,3):
        P=Q+n*(np.array(s0)-1);K=kv(P);z=(K**2).sum(-1)
        if best is None:best,KB=z.copy(),K.copy()
        else:m=z<best;best[m]=z[m];KB[m]=K[m]
    Km=np.sqrt(best)
    for m,q in enumerate(qs):
        G=np.fft.fftn(F[m],axes=(0,1,2))/n**1.5;p=(abs(G)**2).sum(-1);tot=p.sum();v=kv(np.array([q],float))[0];k0=np.sqrt((v**2).sum());co=(KB@v)/np.maximum(Km*k0,1e-9)
        near=(co>np.cos(np.pi/6))&(Km<1.6*k0)&(Km>.4*k0);
        # long-wave spin sector only
        z=np.argwhere(near);good=0
        for t in z:
            e,U=modes(KB[tuple(t)][:3]*1.0-KB[tuple(t)][3],n);i=np.argsort(abs(e))[:2];good+=(abs(np.linalg.solve(U,G[tuple(t)])[i])**2*(abs(U[:,i])**2).sum(0)).sum()
        ks=Km*np.sqrt(.75)*2*np.pi/n;ed=[0,.05,.1,.15,.2,.3,.4,.6,.9,1.3,9];H=[p[(ks>=ed[i])&(ks<ed[i+1])].sum()/tot for i in range(10)];fw=(co>np.cos(np.pi/6))
        0 and print('   power by k:',' '.join('%g:%.2f'%(ed[i+1],H[i]) for i in range(10)),'| forward 30deg, any k %.2f'%(p[fw].sum()/tot));kL=np.sqrt(.75)*k0*2*np.pi/L;print('   k %.3f -> %.3f total %.5f | same wave %.4f | lost %.4f'%(kL,kL*L/n,tot,p[tuple(np.array(q)%n)]/tot,1-good/tot),'power grows as width^%.2f'%(np.log(tot)/np.log(n/L)) if n>L else '',flush=True);print('DATA',h,np.sqrt(kL*kL*L/n),1-good/tot,n/L,seed,MODE,file=open('hw_w.dat','a'))
if __name__=='__main__':
    a=sys.argv;L,T=int(a[1]),int(a[2]);run(L,T,float(a[3]),int(a[4]),int(a[5]),[tuple(map(int,x.split(','))) for x in a[6].split('/')],a[7])
