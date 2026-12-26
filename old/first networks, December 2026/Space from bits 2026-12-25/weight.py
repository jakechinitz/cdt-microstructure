import numpy as np
from scipy.integrate import solve_ivp
R=[];cur=None
for l in open('/tmp/dev/undo.out'):
    if l.startswith('RUN'):cur=(l.split(),[])
    elif l.startswith('END'):R.append((cur[0],np.array(cur[1],float)))
    elif cur:cur[1].append([float(x) for x in l.split()])
def M(n):return np.cumsum(np.array([0,3,3,7]+[3*(s-1) for s in range(4,n+1)],float)[:n+1])
def w(x,i,h=5):
    c=np.polyfit(np.arange(-h,h+1),x[i-h:i+h+1],2);return 2*c[2]*2*c[0]/c[1]**2
kap=.656;low=9
for h,D in R:
    t,K,E,B,X=D.T;V0=K[0];x=K-V0;N=B[:3].sum();box=(round(V0**(1/3))+np.cumsum(B)-np.cumsum(X))**3;T=int(np.where(K<.17*box)[0].max());T=min(T,int(t[-1])-0);ks=[i for i in range(12,T-4,4)];W=[w(x,i) for i in ks];s='%s seed %s start %d V/V0 %.0f usable to tick %d | w:'%(h[1],h[7],N,K[T]/V0,T)+' '.join('%d:%.2f'%a for a in zip(ks,W))
    if h[1] in 'BF':low=min(low,min(W))
    if h[1]=='F':s+=' | law '+' '.join('%.2f'%((1+2*q)/(1+q)) for q in [.004*x[i]/2/N for i in ks])
    if h[1]=='X':
        Mc=M(len(t));td=10;ref=[r for r in R if r[0][1]=='B' and r[0][7]==h[7]][0][1][:,1];d=X.sum();kd=[(ref[i]-K[i])/(d*Mc[i-td]) for i in range(16,min(T,len(t)-1)+1,4)];s+=' | undone %d, effect of each %s'%(d,' '.join('%.2f'%q for q in kd))+' | births in same web %s'%' '.join('%.2f'%((ref[i]-V0)/(N*Mc[i-1])) for i in range(16,T+1,8))
    if h[1]=='L':
        f=lambda s_,y:[y[1],3*kap*N*(V0/max(y[0],V0))**(1/3)];y=solve_ivp(f,(1,t[-1]),[V0,0],t_eval=t[1:]).y[0];r=(K[1:]/y)**(1/3);s+=' | width web/light law %s worst %.1f%% | left %d of %d'%(' '.join('%.3f'%r[i-1] for i in range(8,T+1,8)),100*max(abs(r[:T]-1)),N-X.sum(),N)
    print(s)
print('lowest w in one-way runs %.2f'%low)
