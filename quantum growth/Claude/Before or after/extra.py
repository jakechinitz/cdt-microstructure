import sys,os;os.chdir('../../../web/Continuing layers');sys.path.insert(0,'.')
from multi import *
import cont
rng=np.random.default_rng(2)
def do(nm,C,m,R=3.1):
    w=Web([(0,C)],R);t=w.tick;P=w.pieces();a,b=w.isok(P)
    fl=np.array([sum(v) for v,r in w.id]);base=np.array([not any(r) for v,r in w.id])
    ix={v:i for i,(v,r) in enumerate(w.id) if not any(r)}
    def across(T): return sum(1 for i in range(len(t)) for y,f in w.nb[i] if t[i]<=T<t[y])
    def flat(T): return sum(1 for v in ix for f in range(4) if tuple(q+(g==f) for g,q in enumerate(v)) in ix and sum(v)==T)
    ids=w.id;w.id=[tuple(v[f]+r[f]/(w.H[v,f]+1) for f in range(4)) for v,r in ids];V=cont.volume(w,P);w.id=ids
    n=collections.Counter(sum(c) for c in C);L=[across(T)-flat(T) for T in range(m+3)];S=[V[cont.T==T+.5][0] for T in range(m+3)]
    print(nm,'| impossible',(~a).sum(),(~b).sum(),'\n  cells ',[n[T] for T in range(m+3)],'\n  links ',L,'\n  space ',np.round(S,2).tolist(),'\n  middle: links/space %.2f, links/cells %.2f  %.0fs'%(sum(L[3:m-1])/sum(S[3:m-1]),sum(L[3:m-1])/sum(n[T] for T in range(3,m-1)),time.time()-t0),flush=True)
box=list(itertools.product(range(-1,7),repeat=3));lay=lambda k,m,p:[(0,)+c for c in box if max(c)-min(c)<=k and 0<=sum(c)<=m and rng.random()<p]
do('thread',[(0,(s+2)//3,(s+1)//3,s//3) for s in range(10)],9)
for k,m,p in ((1,9,1),(2,9,1),(3,8,1),(1,9,.6),(2,9,.6),(3,8,.6)): do('width %d fill %.1f'%(k,p),lay(k,m,p),m)
