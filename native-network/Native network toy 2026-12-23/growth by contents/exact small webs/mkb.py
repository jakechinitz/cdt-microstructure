import sys;DIM=tuple(map(int,sys.argv[1].split('x')));L=0;k=int(sys.argv[2]);out=sys.argv[3];seed=int(sys.argv[4]) if len(sys.argv)>4 else 1
sys.argv=['x'];sys.path.insert(0,'/tmp/mv')
import random,verify as V
from verify import PERM,flat
random.seed(seed)
b=V.parse('/tmp/mv/p10','pillow')[0];K,opens,gl=b;kind=V.web(b);idx={};c=[0,0]
for x in range(K): idx[x]=c[kind[x]];c[kind[x]]+=1
inner={}
for a,fa,bb,fb,sh in gl:
    if kind[a]==0:inner[idx[a],fa]=(idx[bb],V.perm_from(fa,fb,sh))
    else:inner[idx[bb],fb]=(idx[a],V.perm_from(fb,fa,sh))
oa=[(idx[x],f) for x,f in opens if kind[x]==0][0];ob=[(idx[x],{0:1,1:0}.get(f,f)) for x,f in opens if kind[x]==1][0]
def close():
    for g in range(12):
        if PERM[g][oa[1]]==ob[1]:
            t=dict(inner);t[oa]=(ob[0],g);r=V.analyse(t)
            if r['loops']==30 and r['tunnels'][0]==0:return PERM[g]
Kt=close()
comp=lambda f,g:tuple(f[g[i]] for i in range(4));inv=lambda p:tuple(p.index(i) for i in range(4))

A_,B_,C_=DIM
s={}
for a in range(A_*B_*C_):
    X_,Y_,Z_=a%A_,a//A_%B_,a//A_//B_
    for j in range(4): s[a,j]=((X_+(j==1))%A_+A_*((Y_+(j==2))%B_+B_*((Z_+(j==3))%C_)),0)
n=A_*B_*C_;N00=n
for j in range(k):
    key=random.choice([q for q in s if q[0]<N00]) if j else (0,0)
    b0,h=s[key];H=PERM[h];X=[q for q in PERM if q[key[1]]==ob[1]][0]
    # Y K^-1 X = H on ports, so Y = H X^-1 K
    Y=comp(H,comp(inv(X),Kt))
    for (a,f),(q,g) in inner.items(): s[n+a,f]=(n+q,g)
    s[key]=(n+ob[0],PERM.index(X));s[n+oa[0],oa[1]]=(b0,PERM.index(Y));n+=5
r=V.analyse(s);print(out,r)
f=open(out,'w');f.write("%d\n"%n)
for (a,p),(b,g) in s.items():f.write("%d %d %d %d %d %d %d\n"%((a,p,b)+PERM[g]))
