# variant C: freeze everything further than k steps from the opened face; free edges only
import cont2 as c2,sys
from cont2 import *
from collections import deque
i=1;var=sys.argv[1];k=int(sys.argv[2]);sg=float(sys.argv[3]);seed=int(sys.argv[4]);tm=float(sys.argv[5])
w,x0,tab=setup(1);sl,L=slices();ids0={v for t in sl[0] for v in t}
# cell adjacency through faces
fc=defaultdict(set)
for a,b in zip(w.cell,w.face): fc[b].add(a)
adj=defaultdict(set)
for s_ in fc.values():
    a,b=s_;adj[a].add(b);adj[b].add(a)
lq=np.array([L[q] for q in w.keys]);o=w.ev(np.log(lq));new=[c for c in range(w.nc) if o['v'][c]/V0<.5];assert len(new)==10
d={c:0 for c in new};Q=deque(new)
while Q:
    a=Q.popleft()
    for b in adj[a]:
        if b not in d: d[b]=d[a]+1;Q.append(b)
print('cells by steps from the pocket',[sum(v==j for v in d.values()) for j in range(8)])
fr=np.zeros(w.ne,bool)
for t,c in enumerate(w.cell):
    if d[c]>k: fr[w.te[t]]=True
print('frozen cells',sum(v>k for v in d.values()),'free lengths',(~fr).sum(),flush=True)
E0=W.ev
def ev(self,x,jac=True):
    o=E0(self,x,jac)
    for q in ('JR','JA','Jv','JD'):
        if q in o: o[q][:,fr]=0
    return o
W.ev=ev
B0=c2.bval
def bval(w,o,x,mu=.05):
    f,g,b=B0(w,o,x);g[fr]=0;return f,g,b
c2.bval=bval
n=np.random.default_rng(seed).normal(size=w.ne);n[fr]=0
x=faces(w,x0+sg*n);x,o,s,b=follow(w,x,var,tmax=tm);print('END s',s,'worst shape %.1e'%np.exp(-b.max()),'frozen moved %.1e'%abs((x-x0)[fr]).max());tell(w,x,o,0,0);np.save('fr_%s%d_%g_%d.npy'%(var,k,sg,seed),x)
