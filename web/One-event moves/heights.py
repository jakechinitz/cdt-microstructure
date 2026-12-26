import os as _os;_R=_os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..'))
import sys;sys.path.insert(0,_R+'/web/Birth pieces/Edge lengths/front')
from kinds import *
import itertools,math
class Heights:
    def __init__(s,n,TM,h):
        s.n=n;s.TM=TM;H0=(0,0,0,0)
        def lab(x): return tuple(z%n for z in x[:3])+(sum(x),)   # torus label: three residues and the old tick
        s.h=h;H=lambda x: h.get(lab(x),H0)
        inc=lambda x,i:x[:i]+(x[i]+1,)+x[i+1:]
        ids={};pts=[];P=[];s.det=[]
        def vid(x,r):
            k=(lab(x),r)
            if k not in ids: ids[k]=len(ids);pts.append(k)
            return ids[k]
        sg={p:(-1)**sum(p[a]>p[b] for a,b in itertools.combinations(range(4),2)) for p in itertools.permutations(range(4))}
        sub=[t for t in itertools.product((0,1),repeat=4)]
        for T in range(TM):
            for a3 in itertools.product(range(n),repeat=3):
                x=a3+(T-sum(a3),);hs={t:H(tuple(p+q for p,q in zip(x,t))) for t in sub}
                m=tuple(max(hs[t][i] for t in sub if t[i]==0) for i in range(4));nodes={};pos={}
                for a in itertools.product(*(range(v+2) for v in m)):
                    t=tuple(int(a[i]>m[i]) for i in range(4));hh=hs[t];z=tuple(p+q for p,q in zip(x,t));r=tuple(min(a[i],hh[i]) if not t[i] else 0 for i in range(4))
                    nodes[a]=vid(z,r);pos[a]=tuple(t[i]+r[i]/(1+hh[i]) for i in range(4))
                for r in itertools.product(*(range(v+1) for v in m)):
                    for pm in itertools.permutations(range(4)):
                        a=r;v=[nodes[a]];q=[pos[a]]
                        for i in pm:
                            a=inc(a,i);y=nodes[a]
                            if y==v[-1]: break
                            v.append(y);q.append(pos[a])
                        if len(v)==5: P.append((tuple(v),pm));s.det.append(np.array(q[1:])-np.array(q[0]));s.det[-1]=s.det[-1]*sg[pm] if False else (s.det[-1],sg[pm])
        s.P=P;s.pts=pts;s.arrows={}
        for a,(l,r) in enumerate(pts):
            x=l[:3]+(l[3]-sum(l[:3]),);hh=H(x)
            for i in range(4):
                if r[i]<hh[i]: k=(l,inc(r,i))
                else:
                    y=inc(x,i);g=H(y);k=(lab(y),tuple(0 if j==i else min(r[j],g[j]) for j in range(4)))
                if k in ids: s.arrows[a,i]=ids[k]
        t={};order=sorted(range(len(pts)),key=lambda v:(pts[v][0][3],sum(pts[v][1])))
        for v in order: t[v]=pts[v][0][3]+0
        for v in order:
            for i in range(4):
                b=s.arrows.get((v,i))
                if b is not None: t[b]=max(t[b],t[v]+1)
        s.t=t
    def ticks(s): return s.t
def valid(w):
    W=collections.Counter();TM=w.TM
    for v,f in w.P:
        for i in range(5): W[tuple(sorted(v[:i]+v[i+1:]))]+=1
    lay=lambda q:[w.pts[z][0][3] for z in q]
    bad=sum(c>2 or (c==1 and min(lay(q))>=3 and max(lay(q))<TM-3) for q,c in W.items())
    D=np.linalg.det(np.array([d for d,g in w.det]))*np.array([g for d,g in w.det]);wrong=sum(w.t[a]>=w.t[b] for v,f in w.P for a,b in zip(v,v[1:]))
    # does every joined pair follow links
    return bad,int((D<=1e-9).sum()),wrong
def price(w):
    TM=w.TM;t=w.t;E=sorted({(v[i],v[k]) for v,f in w.P for i,k in PR});res,multi=fewest(w,t,E);ok=lambda a,b:w.pts[b][0][3]<TM-1
    nop=sum(res[e] is None and ok(*e) for e in E);L={}
    for (a,b),r in res_items(res): L[a,b]=(r,(t[b]-t[a])**2/9)
    V=[v for v,f in w.P if w.pts[v[4]][0][3]<TM-1]
    d=np.array([[L[v[i],v[k]] for i,k in PR] for v in V]);e=np.linalg.eigvalsh(np.array(gv(jnp.array(d[:,:,0]+d[:,:,1]))));g=np.linalg.eigvalsh(np.array(gv(jnp.array(d[:,:,0]-d[:,:,1]))))
    notreal=int(((e[:,0]<1e-9)|(g[:,0]>-1e-9)|(g[:,1]<1e-9)).sum());vol=np.sqrt(np.maximum(0,np.prod(e,1)))/24
    pos=np.array([w.pts[z][0][3] for z in range(len(w.pts))])
    ins=lambda a,b,c:(pos[a]>=3)&(pos[c]<TM-3)
    K,two=geo(w,t,0,lo=-99,hi=10**6,inside=ins);return sum(v[1] for v in K.values()),multi,nop,notreal,vol.sum()
def res_items(res): return [(k,(r[0] if r else 0.)) for k,r in res.items()]
if __name__=='__main__':
    n,TM=4,14;c=(0,0,0,6);rng=np.random.default_rng(0);lb=lambda x:tuple(z%n for z in x[:3])+(sum(x),)
    def show(nm,h,cost=True):
        w=Heights(n,TM,h);v=valid(w);p=price(w) if cost else ('-',)*4;print('%-34s'%nm,'extra',sum(map(sum,h.values())),'| walls bad',v[0],'inside out',v[1],'order wrong',v[2],'| not unique',p[1],'no path',p[2],'not real',p[3],'| sum %s'%(p[0] if p[0]=='-' else round(p[0],3)),' %.0fs'%(time.time()-t0),flush=True)
    show('none',{});show('one event',{lb((0,0,0,6)):(1,0,0,0)});show('two on one link',{lb((0,0,0,6)):(2,0,0,0)})
    show('one event on two links of x',{lb((0,0,0,6)):(1,1,0,0)})
    show('patch 2x2x2',{lb((0,a,b,6+d)):(1,0,0,0) for a in (0,1) for b in (0,1) for d in (0,1)})
    for q in (.05,.2,.5):
        h={}
        for x in itertools.product(range(n),range(n),range(n),range(5,9)):
            z=tuple(int(k) for k in (rng.random(4)<q)*rng.integers(1,3,4))
            if any(z): h[x]=z
        show('random %.0f%%'%(100*q),h,cost=q<.4)
