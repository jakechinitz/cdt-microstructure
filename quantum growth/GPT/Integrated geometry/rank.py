from dynamics import exact
import numpy as np,csv
def check(w,r):
    N=448
    times,x,y,F,obs=exact(48,r,N,'amplitude')
    k=np.arange(N+1)+1
    V=k[:,None]+k
    for t,f,(m,sd,edge) in zip(times,F,obs):
        amp=np.zeros((N+1,N+1),complex);amp[x,y]=f
        p=abs(f)**2
        diff=p@(x-y)**2
        corr=(sd**2-diff)/(sd**2+diff)
        u,s,h=np.linalg.svd(amp,full_matrices=False)
        for rank in [1,2,4,8,16,32,64]:
            mass=(s[:rank]**2).sum()
            P=abs((u[:,:rank]*s[:rank])@h[:rank])**2/mass
            mu=(P*V).sum()
            sigma=np.sqrt((P*(V-mu)**2).sum())
            w.writerow([r,t,m,sd,np.sqrt(diff),corr,rank,mass,mu/m-1,sigma/sd-1])
    print(r,'final correlation',corr,flush=True)
with open('rank.csv','x',newline='') as f:
    w=csv.writer(f);w.writerow('r t exact sd sd_diff corr rank mass mean_err sd_err'.split())
    for r in [.99,.85,1.]:check(w,r);f.flush()
