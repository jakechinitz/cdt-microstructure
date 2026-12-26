import os as _os;_R=_os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../../..'))
import sys,time;t0=time.time();sys.path.insert(0,_R+'/web/Birth pieces/Edge lengths');sys.path.insert(0,_R+'/local growth/Native 3D/Fixed histories/Birth walls/Collisions')
from edge import *
from direct import History
class R(Problem):
    def __init__(s,n,TM,spots):
        super().__init__('low',n,TM,spots);w=History(n,TM,spots);t=w.ticks();s.w=w
        out=collections.defaultdict(list)
        for (a,i),b in w.arrows.items(): out[a].append((b,i))
        s.out=out;s.hi=t;s.memo={}
    def paths(s,a,b,sign):
        # best number of links from a to b and all landing places of such paths
        if a==b: return 0,frozenset([(0,0,0,0)])
        if s.hi[a]>=s.hi[b]: return None
        k=(a,b,sign)
        if k in s.memo: return s.memo[k]
        best=None;S=set()
        for x,f in s.out[a]:
            r=s.paths(x,b,sign)
            if r is None: continue
            m=r[0]+1
            if best is None or m*sign>best*sign: best=m;S=set()
            if m==best:
                for d in r[1]: q=list(d);q[f]+=1;S.add(tuple(q[z]-min(q) for z in range(4)))
        s.memo[k]=None if best is None else (best,frozenset(S));return s.memo[k]
    def rule(s,sign):
        x=np.zeros(len(s.fi));multi=0;none=0;s.multi=[]
        for q,e in enumerate(s.fi):
            r=s.paths(*s.E[e],sign)
            if r is None: none+=1;continue
            v=np.array(sorted(r[1]))@n3
            if len(v)>1: multi+=1;s.multi.append(q)
            x[q]=(v.mean(0)**2).sum() if len(v)>1 else (v[0]**2).sum()
        return x,multi,none
if __name__=='__main__':
    p=R(4,30,[(0,0,0,8)])
    print('leftover links',len(p.fi))
    for name,sg in (('A most links',1),('B fewest links',-1)):
        x,mu,no=p.rule(sg);m=p.mins(x);print(name,'| more than one landing place',mu,' no path at all',no,'| pieces not real: imaginary',m[3],' real',m[4],'of',len(p.PA),'| smallest shape %.4f'%m[0],' %.0fs'%(time.time()-t0),flush=True)
        if m[3]==0: print('   sum',p.total(x))
