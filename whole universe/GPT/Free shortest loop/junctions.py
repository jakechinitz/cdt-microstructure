# Exploratory analysis only. Suppress paths through multi-wall vertices,
# without editing, rescoring or resampling the geometry.
from review import *
import independent,inspect
f=inspect.getsource(independent.adjacency).replace('def adjacency','def spans').replace('    return A','    return A,{x:max(h.values())-min(h.values()) for x,h in height.items()}')
exec(f)
def loop_in(A,skip):
    # Find the shortest unit loop in the induced graph at most 2N+10 hops.
    # This bound is diagnostic. Check existence independently by cycle gcd.
    B={x:[(y,z) for y,z in e if y not in skip] for x,e in A.items() if x not in skip}
    p={};eligible=set();total=0;largest=0
    for x in B:
        if x in p:continue
        q=[x];p[x]=0;g=0
        for a in q:
            for b,z in B[a]:
                if b not in p:p[b]=p[a]+z;q.append(b)
                else:g=math.gcd(g,p[a]+z-p[b])
        if g==1:eligible.update(q)
        total+=1;largest=max(largest,len(q))
    if not eligible:return 0,0,largest,total
    cap=2*len(B)+10;best=cap
    for x in eligible:
        if not any(z for y,z in B[x]):continue
        q=deque([(x,0,0)]);seen={(x,0)}
        while q:
            i,n,l=q.popleft()
            if l+1>=best:break
            for j,z in B[i]:
                if j==x and abs(n+z)==1:best=l+1;break
                if (j,n+z) not in seen:seen.add((j,n+z));q.append((j,n+z,l+1))
    assert best<cap
    return best,len(eligible),largest,total
def measure(rows):
    A,s=spans(rows)
    skip={x for x,d in s.items() if d>=2}
    l,reach,largest,groups=loop_in(A,skip)
    assert not l or l>=10
    v=Counter(x for r in rows for x in r[:5]);h=max(v.values())
    return dict(wide=len(skip),wideFraction=len(skip)/len(A),maxspan=max(s.values()),zero=sum(i==0 for i in s.values()),peakwide=int(any(v[x]==h for x in skip)),regularLoop=l,windingVertices=reach,remaining=len(A)-len(skip),largestRegular=largest,groups=groups)
if __name__=='__main__':
    out=[]
    for n in names:
        with open(n+'.bin','rb') as file:
            for sw in range(20,6001,20):
                j,N=struct.unpack('<ii',file.read(8));assert j==sw
                data=list(struct.iter_unpack('<15h',file.read(30*N)))
                out.append(dict(name=n,sweep=sw,**measure(data)))
        u=out[-150:]
        print(n,'count',Counter(t['wide'] for t in u),'span',Counter(t['maxspan'] for t in u),'regular',Counter(t['regularLoop'] for t in u),'peak',sum(t['peakwide'] for t in u),flush=True)
    prev.save('junctions.csv',out)
