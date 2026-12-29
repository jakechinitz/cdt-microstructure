import json,numpy as np,time
P=json.load(open('/tmp/act.json'));F0=12.
def en(N,a,b,k,m,p):return k*(N-a)**2/(N+a)+k*(N-b)**2/(N+b)
def run(n,V,th,R=600,steps=14000,seed=0):
    k,m,p=th;rng=np.random.default_rng(seed);u=np.arange(n)-n/2+.5;B=.545*V**.25
    s=np.where(abs(u)<B*np.pi/2,np.cos(np.clip(u/B,-np.pi/2,np.pi/2))**3,0);N=np.tile(s/s.sum()*(V-50*n)+50,(R,1));r=np.arange(R);acc=[]
    G=[];W=[];Z=[]
    for t in range(steps):
        i=rng.integers(0,n,R);j=(i+rng.integers(2,n-1,R))%n
        sg=np.sqrt(27*np.minimum(N[r,i],N[r,j]))*1.2+8;d=rng.normal(size=R)*1.0
        # symmetric step sizes chosen from a fixed menu
        d=d*rng.choice([15.,60.,200.,400.],R)
        a,b=N[r,i],N[r,j];A=a+d;Bq=b-d;ok=(A>F0)&(Bq>F0);A1=np.where(ok,A,a);B1=np.where(ok,Bq,b)
        def loc(x,q):return k*((x-N[r,(q-1)%n])**2/(x+N[r,(q-1)%n])+(x-N[r,(q+1)%n])**2/(x+N[r,(q+1)%n]))+m*np.cbrt(x)+p*np.log(x)
        dE=loc(A1,i)-loc(a,i)+loc(B1,j)-loc(b,j);g=ok&(np.log(rng.random(R))<-dE)
        N[r,i]=np.where(g,A,a);N[r,j]=np.where(g,Bq,b)
        if t>steps*.4 and t%50==0:
            S=np.zeros_like(N)
            for M in(np.roll(N,1,1),np.roll(N,-1,1)):S+=k*(N-M)*(N+3*M)/(N+M)**2
            S+=m/3*N**(-2/3)+p/N;w=(N-F0)/(V-F0*n);G.append((w*S).sum(1).mean()-(n-1)/(V-F0*n))
            if n==40:
                q=N.max(1);W.append(np.mean([fw(v) for v in N[:60]]));Z.append(np.mean(N.sum(1)**2/(N*N).sum(1)))
    return np.mean(G),np.std([np.mean(x) for x in np.array_split(G,8)])/8**.5,(np.mean(W),np.mean(Z)) if W else None
def fw(v):
    v=v-v.min();q=int(v.argmax());h=v.max()/2;t=0.
    for s in (1,-1):
        c=0
        while c<len(v)-1 and v[(q+s*(c+1))%len(v)]>=h:c+=1
        x,y=v[(q+s*c)%len(v)],v[(q+s*(c+1))%len(v)];t+=c+(x-h)/(x-y)
    return t
V=16000;D=107
for key in('16k web2|no size term','16k web2|with ln N','64k smooth old C40|with ln N'):
    th=P[key];t0=time.time();o=run(40,V,th,R=300,steps=24000);print(key,'| ring of 40: width %.1f eff layers %.1f (web 2 real: about 8, 14)'%o[2],flush=True)
    for x in(.6,.7,.8):
        a=run(20,x*V,th,seed=1);b=run(20,(1-x)*V,th,seed=2);pull=D/2*(b[0]-a[0]);e=D/2*np.hypot(a[1],b[1])
        cl=D/2*.83/2*(1/np.sqrt((1-x)*V-1000)-1/np.sqrt(x*V-1000))
        print('   share %.0f%%: pull on bigger hump %+.3f +- %.3f pieces/sweep | my rough estimate %.3f | ratio %.2f'%(100*x,pull,e,cl,pull/cl),flush=True)
    if time.time()-t0>70:print('slow')
