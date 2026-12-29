import sys,collections,math,itertools
from pynauty import Graph,certificate,autgrp
K0,K4=float(sys.argv[1]),float(sys.argv[2])
cnt=collections.Counter();info={};memo={}
def canon(line):
    A,_,B=line.partition('|');a=list(map(int,A.split()));cells=[tuple(sorted(a[i:i+5])) for i in range(0,len(a),5)]
    b=list(map(int,B.split()));ar=[(b[i],b[i+1]) for i in range(0,len(b),2)]
    vs=sorted({x for c in cells for x in c});ix={x:i for i,x in enumerate(vs)};n=len(vs);N=n+len(cells)
    adj={n+i:[ix[x] for x in c] for i,c in enumerate(cells)}
    m=len(ar)
    for i,(u,w) in enumerate(ar):adj[N+i]=[ix[u],N+m+i];adj[N+m+i]=[ix[w]]
    col=[set(range(n)),set(range(n,N))]+([set(range(N,N+m)),set(range(N+m,N+2*m))] if m else [])
    g=Graph(N+2*m,directed=False,adjacency_dict=adj,vertex_coloring=col)
    ce=certificate(g)
    k=(n,len(cells),len(ar),ce)
    if k not in info:
        ag=autgrp(g);info[k]=ag[1]*10**ag[2]
    return k
tot=0
for line in sys.stdin:
    k=memo.get(line)
    if k is None:k=memo[line]=canon(line)
    cnt[k]+=1;tot+=1
w={k:math.exp(K0*k[0]-K4*k[1])/info[k] for k in cnt};Z=sum(w.values())
print('samples',tot,'different webs',len(cnt),'by points',dict(sorted(collections.Counter(k[0] for k in cnt).items())))
chi=0;df=0
for k,c in cnt.most_common(14):print(' points %d pieces %d timelike %d symmetry %d: seen %.4f should be %.4f'%(k[0],k[1],k[2],info[k],c/tot,w[k]/Z))
big=[k for k in cnt if w[k]/Z*tot>200];print('classes compared',len(big),'largest relative gap %.3f'%max(abs(cnt[k]/tot/(w[k]/Z)-1) for k in big),'total variation %.4f'%(sum(abs(cnt[k]/tot-w[k]/Z) for k in cnt)/2))
