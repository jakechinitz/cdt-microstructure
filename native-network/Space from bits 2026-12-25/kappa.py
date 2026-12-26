import numpy as np,sys
R=[];cur=None
for l in open(sys.argv[1]):
    if l.startswith('RUN'):cur=(l.split(),[])
    elif l.startswith('END'):R.append((cur[0],np.array(cur[1],float)))
    elif cur:cur[1].append([float(x) for x in l.split()])
def M(n):
    m=np.array([0,3,3,7]+[3*(s-1) for s in range(4,n+1)],float)[:n+1];return np.cumsum(m)
out={}
for h,D in R:
    t,K,E,B=D.T;L=round(K[0]**(1/3));Mc=M(len(t));P=np.array([sum(B[s]*Mc[i-s] for s in range(i+1)) for i in range(len(t))]);box=(L+np.cumsum(B))**3
    ok=(K<.15*box)&(P>K[0]);k=(K-K[0])[ok]/P[ok]
    if ok.sum()<3:print(h[1],h[7],'too few');continue
    out.setdefault(h[1],[]).append(np.median(k[-8:]));T=t[ok]
    print('%s seed %s births %s V/V0 up to %.0f (ticks %d-%d) | kappa early %.3f mid %.3f late %.3f | events per unit %.2f'%(h[1],h[7],h[9],K[ok][-1]/K[0],T[0],T[-1],k[0],k[len(k)//2],k[-1],np.mean((E/K)[ok])))
v=np.concatenate(list(out.values()));print('mean %.3f, all within %.0f%% of it'%(v.mean(),100*max(abs(v/v.mean()-1))),{a:np.round(b,3).tolist() for a,b in out.items()})
