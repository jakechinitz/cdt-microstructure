import sys,os;os.chdir('../../../web/Continuing layers');sys.path.insert(0,'.')
from multi import *
rng=np.random.default_rng(1)
for k,m,p in ((1,9,.7),(2,8,.5),(2,8,.8),(3,7,.4),(3,7,.7)):
    C=[(0,)+c for c in itertools.product(range(-1,6),repeat=3) if max(c)-min(c)<=k and 0<=sum(c)<=m and rng.random()<p]
    w=Web([(0,C)],3.3);t=w.tick;new=np.array([any(r) for v,r in w.id]);ok=w.rad<w.R-1.2
    base=collections.Counter();r=[]
    for T in range(2,m):
        # links crossing just after tick T, whole window, minus the same window without the extra events
        c=sum(1 for i in range(len(t)) if ok[i] and t[i]<=T for y,f in w.nb[i] if t[y]>T);e=sum(1 for i in range(len(t)) if ok[i] and t[i]<=T and w.nb[i] and all(t[y]>T for y,f in w.nb[i]));part=sum(1 for i in range(len(t)) if ok[i] and t[i]<=T and 0<sum(t[y]>T for y,f in w.nb[i])<4)
        lv=sum(1 for i in range(len(t)) if ok[i] and t[i]==T);r.append((lv,c,c/lv))
    r=np.array(r);print('ragged k%d fill %.1f: %d new events, events on slice %d-%d, links across per event %.3f to %.3f'%(k,p,len(C),r[:,0].min(),r[:,0].max(),r[:,2].min(),r[:,2].max()),'outs',collections.Counter(len(w.nb[i]) for i in np.nonzero(w.rad<w.R-2.1)[0]),flush=True)
