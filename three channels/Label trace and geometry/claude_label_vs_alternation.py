import re,numpy as np
s=open('/tmp/lab.py').read().split("for nm,d,lo in")[0];exec(s)
B=sorted(glob.glob(H+'ordinary3_Grown32k01/measurement/block_*'));B=[b for b in B if int(b[-8:])>=100000][:-1]
R=[];fr=[]
for b in B:
    try:R.append(frame(b));fr.append(int(b[-8:]))
    except Exception as e:print('skip',b[-8:],repr(e)[:50])
    if time.time()-t0>120:break
A=np.array(R,float);np.save('/tmp/alt.npy',A);print(A.shape,fr[0],fr[-1],'sec %.0f'%(time.time()-t0))
sg=(-1.)**np.arange(40)
for i in(0,1):
    N,nv,n3,w,big=[A[:,i,k] for k in range(5)];M=N>=.35*N.max(1,keepdims=True);M=M&np.roll(M,1,1)&np.roll(M,-1,1)
    d=lambda y:y-.5*(np.roll(y,1,1)+np.roll(y,-1,1))
    al=np.array([(sg*d(np.log(big)))[t][M[t]].mean() for t in range(len(N))])*100;S=np.sign(al.mean());al*=S
    wc=w-w.sum()/N.sum()*N;lw=wc.sum(1)
    con=np.array([(S*sg*d(wc))[t][M[t]].mean() for t in range(len(N))])
    c=lambda a,b:np.cov(a,b)[0,1];bs=[]
    for k in range(200):
        z=np.random.default_rng(k).integers(0,len(al)//8,len(al)//8);ii=np.concatenate([np.arange(q*8,q*8+8) for q in z]);bs.append(c(al[ii],lw[ii]))
    h=len(al)//2
    print('web %d alternation %.1f (sd %.1f) | ln weight spread %.2f | shift %+.2f +- %.2f = %+.1f%% (halves %+.2f %+.2f) | busy layer minus neighbours, ln weight per layer %+.3f +- %.3f'%(i+1,al.mean(),al.std(),lw.std(),c(al,lw),np.std(bs),100*c(al,lw)/al.mean(),c(al[:h],lw[:h]),c(al[h:],lw[h:]),con.mean(),con.std()/np.sqrt(len(con)/8)))
