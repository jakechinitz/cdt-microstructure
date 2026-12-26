from kinds import *
import itertools
class Straight:
    # families: 0=i, 1=j, 2=l, 3=m. Same filling as GPT's direct.py, open patch, heights given by hand
    def __init__(s,twin,D,R):
        def H(x): return ((1 if x[0]==0 and x[1]>=0 else 0) if twin else 0, 1 if x[1]==0 and x[0]>=0 else 0,0,0)
        inc=lambda x,i:x[:i]+(x[i]+1,)+x[i+1:]
        ids={};pts=[];P=[]
        def vid(x,r):
            k=(x,r)
            if k not in ids: ids[k]=len(ids);pts.append(k)
            return ids[k]
        for x in itertools.product(range(-3,4),range(-3,4),range(-R,R+1),range(-R,R+1)):
            end=tuple(z+1 for z in x);m=tuple(H(end[:i]+(end[i]-1,)+end[i+1:])[i] for i in range(4));nodes={}
            for a in itertools.product(*(range(v+2) for v in m)):
                z=x
                for i in range(4):
                    if a[i]>m[i]: z=inc(z,i)
                h=H(z);nodes[a]=vid(z,tuple(min(a[i],h[i]) if a[i]<=m[i] else 0 for i in range(4)))
            for r in itertools.product(*(range(v+1) for v in m)):
                for pm in itertools.permutations(range(4)):
                    a=r;v=[nodes[a]]
                    for i in pm:
                        a=inc(a,i);y=nodes[a]
                        if y==v[-1]: break
                        v.append(y)
                    if len(v)==5: P.append((tuple(v),pm))
        s.P=P;s.pts=pts;s.arrows={}
        for a,(x,r) in enumerate(pts):
            h=H(x)
            for i in range(4):
                k=(x,inc(r,i)) if r[i]<h[i] else (inc(x,i),r[:i]+(0,)+r[i+1:])
                if k in ids: s.arrows[a,i]=ids[k]
        # clock: longest path, plus D extra ticks behind both fronts
        t={}
        for v,(x,r) in enumerate(pts):
            q=(x[1]>=1 and x[0]>=0)+(twin and x[0]>=1 and x[1]>=0)
            t[v]=sum(x)+sum(r)+int(q)+(D if x[0]>=0 and x[1]>=0 else 0)
        assert all(t[b]>t[a] for (a,i),b in s.arrows.items()),'clock'
        s.t=t
if __name__=='__main__':
    for twin in (False,True):
        for D in (0,1,2):
            w=Straight(twin,D,4);pos=np.array([x for x,r in w.pts])
            ins=lambda a,b,c:(pos[a][:,2]==0)&(pos[a][:,3]==0)&(abs(pos[a][:,0])<=2)&(abs(pos[a][:,1])<=2)&(pos[c][:,0]<=3)&(pos[c][:,1]<=3)
            K,two=geo(w,w.t,0,lo=-99,hi=99,inside=ins);far=0
            print('pair  ' if twin else 'single','D',D,'price per cell %.4f'%sum(v[1] for v in K.values()),'gross %.2f'%sum(abs(v[1]) for v in K.values()),'bent loops per cell',sum(v[0] for v in K.values()),' %.0fs'%(time.time()-t0),flush=True)
