import os as _os;_R=_os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../..'))
import sys,time,numpy as np,itertools,collections
sys.path.insert(0,_R+'/local growth/Native 3D/Fixed histories/Birth walls/Collisions')
t0=time.time()
from direct import History
import shape as sh
# 1. GPT's two edges, my own derivative (jax) of angles and volume
from edge import *
w=History(4,24,[(0,0,0,8),(2,1,3,11)]);t=w.ticks()
inc=collections.defaultdict(list)
for v,f in w.P:
    for i,k in PR:
        if t[v[k]]-t[v[i]]==6: inc[v[i],v[k]].append(v)
kinds={}
for (a,b),L in inc.items():
    pats=collections.Counter(tuple(t[x]-t[a] for x in v) for v in L)
    if len(pats)==1 and len(L)==24: kinds.setdefault(next(iter(pats)),((a,b),L))
q=lambda m,x: x if m==6 else 2*m*(6-m)/9
vol=lambda L: jnp.sqrt(jnp.linalg.det(gram(L)))/24
for pat in [(0,1,4,5,6),(0,3,4,5,6)]:
    if pat not in kinds: print('missing',pat,list(kinds)); continue
    (a,b),Ls=kinds[pat];xs=np.linspace(.01,2.66,200);out=[]
    base=lambda x: jnp.array([q(pat[k]-pat[i],x) for i,k in PR])
    e=PQ[0,4];r3=collections.Counter(v[j] for v in Ls for j in (1,2,3));lev={v[j]:pat[j] for v in Ls for j in (1,2,3)}
    for x in xs:
        g=float(jax.grad(piece)(base(x))[e])*24+sum(2*np.pi*float(jax.grad(lambda z:area(z,q(l,x),q(6-l,x)))(x)) for l in lev.values());dv=24*float(jax.grad(vol)(base(x))[e]);out.append((g,dv))
    kinds[pat]=np.array(out)
A,B=kinds[0,1,4,5,6],kinds[0,3,4,5,6];d=A[:,0]*B[:,1]-A[:,1]*B[:,0]
k=np.argmin(abs(xs-4/3));print('certificate: at x=4/3 edge A  R\' %.5f  V\' %.5f | R\'_A largest over range %.4f | mixed determinant between %.4f and %.4f'%(A[k,0],A[k,1],A[:,0].max(),d.min(),d.max()),' %.0fs'%(time.time()-t0),flush=True)
# 2. cost against width
for n in (3,4,5,6):
    TM=20+4*n
    w=History(n,TM,[(0,0,0,8)]);tt=w.ticks();r=[sh.score(w,tt,4,TM-5,m) for m in (4,3)]
    print('width',n,'->',n+1,' GPT rule %.2f  control %.2f'%(r[0]['regge'],r[1]['regge']),' per n^2: %.2f %.2f'%(r[0]['regge']/n**2,r[1]['regge']/n**2),'clear of ends',r[0]['extent'],TM-5,' %.0fs'%(time.time()-t0),flush=True)
