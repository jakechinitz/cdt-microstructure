import itertools,collections
# flat Z^4 window, one self-finishing birth of family 0 at the centre corner: U = u0 + nonneg steps of families 1,2,3
W=15;L0=3
E4=[tuple(int(i==f) for i in range(4)) for f in range(4)]
ad=lambda x,f,s=1:tuple(x[i]+s*E4[f][i] for i in range(4))
out={};inn={}
def link(x,f,y):out[x,f]=y;inn[y,f]=x
rng=[range(-3,4)]+[range(-L0,W)]*3
V=set(itertools.product(*rng))
for x in V:
    for f in range(4):
        y=ad(x,f)
        if y in V:link(x,f,y)
U=[x for x in V if x[0]==0 and min(x[1:])>=0]
new=lambda u:('n',)+u
for u in U:
    z=out[u,0];link(u,0,new(u));link(new(u),0,z)
for u in U:
    for k in 1,2,3:
        if (new(u)) and ad(u,k) in V:link(new(u),k,new(ad(u,k)))
def core(x):return x[1:] if x[0]=='n' else x
bad=collections.Counter();deep=0;ok=0;miss=0
for x in list(V)+[new(u) for u in U]:
    c=core(x)
    if not(abs(c[0])<=1 and all(-L0+2<=t<W-3 for t in c[1:])):continue
    for i in range(4):
        for j in range(i+1,4):
            for k in range(4):
                if k in(i,j):continue
                b=out.get((x,i));a=out.get((x,j));cc=inn.get((b,k));e=inn.get((a,k))
                d=out.get((cc,j)) if cc else None;t=out.get((e,i)) if e else None
                if d and d==t:ok+=1
                else:
                    miss+=1;bad[sum(c[1:])]+=1
                    m=min(c[1:]);  # distance from the edge of the patch
                    if m>2:deep+=1
print('closed turns',ok,'broken',miss,'broken more than 2 links inside the edge',deep)
print('broken by tick inside the sheet:',[(s,bad[s]) for s in range(0,12)])
print('new events with all four outputs:',all((new(u),k) in out for u in U for k in range(4) if k==0 or u[k]<W-1),' missing inputs only at edge:',all(all((new(u),k) in inn for k in(1,2,3)) for u in U if min(u[1:])>0))
