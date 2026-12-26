from heights import *
def layers(n,TM,h):
    w=Heights(n,TM,h);t=w.t;pos=np.array([p[0][3] for p in w.pts]);out=collections.defaultdict(lambda:[0,0.])
    V=np.array([v for v,f in w.P]);
    for lo in range(0,TM):
        ins=lambda a,b,c:(pos[a]==lo)&(pos[c]<TM-3)
        K,_=geo(w,t,0,lo=-99,hi=10**6,inside=ins)
        if K: out[lo]=[sum(v[0] for v in K.values()),round(sum(v[1] for v in K.values()),3)]
    return dict(out)
lb=lambda n,x:tuple(z%n for z in x[:3])+(sum(x),)
for n,TM,c in ((4,14,6),(4,13,5),(4,16,6),(4,18,7),(5,14,6)):
    print(n,TM,'event at layer',c,layers(n,TM,{lb(n,(0,0,0,c)):(1,0,0,0)}),' %.0fs'%(time.time()-t0),flush=True)
