import numpy as np
rng=np.random.default_rng(0);L=8;T=14
# sheet stack: base Z^4 cells (i,a,b,c) with 0<=t=i+a+b+c<T, space periodic: use coordinates (t,a,b,c), i=t-a-b-c mod n handled by labels
E=[];h={}
def H(t,a,b,c): return h.setdefault((t,a%L,b%L,c%L,),rng.random()<.4)
ev=[]
for t in range(T):
    for a in range(L):
        for b in range(L):
            for c in range(L):
                ev.append((t,a,b,c,0))
                if H(t,a,b,c): ev.append((t+.5,a,b,c,1))
S=set(ev);out={e:0 for e in ev};inn={e:0 for e in ev};links=[]
def add(x,y):
    if y[0]<T and y in S: links.append((x,y));out[x]+=1;inn[y]+=1
for t in range(T):
    for a in range(L):
        for b in range(L):
            for c in range(L):
                x=(t,a,b,c,0);nx=(t+1,a,b,c,0)  # family 0 keeps a,b,c
                if H(t,a,b,c): y=(t+.5,a,b,c,1);add(x,y);add(y,nx)
                else: add(x,nx)
                for d in ((1,0,0),(0,1,0),(0,0,1)):
                    q=((a+d[0])%L,(b+d[1])%L,(c+d[2])%L);add(x,(t+1,)+q+(0,))
                    if H(t,a,b,c) and t+1<T and H(t+1,*q): add(y,(t+1.5,)+q+(1,))
cross=lambda s:sum(x[0]<s<y[0] for x,y in links)
c=[cross(s) for s in np.arange(2.25,11,1)];d=[sum(out[e]-inn[e] for e in ev if s<e[0]<s+1) for s in np.arange(2.25,10,1)]
print('links across',c);print('changes     ',np.diff(c).tolist());print('sum out - in',d,'equal:',np.diff(c).tolist()==d)
