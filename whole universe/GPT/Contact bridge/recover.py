# Recover an integral primal winding from signed dual wall crossings alone.
from measure_bridge import *
from itertools import combinations as C
from collections import defaultdict,Counter,deque
def recover(rows):
    walls={};star=defaultdict(list);adj=[[] for r in rows]
    for i,r in enumerate(rows):
        v=r[:5]
        for x in v:star[x].append(i)
        T=[(a,b) if s>0 else (b,a) for (a,b),s in zip(C(v,2),r[5:]) if s]
        for x in v:
            w=tuple(sorted(set(v)-{x}))
            s=int(all(b==x for a,b in T))-int(all(a==x for a,b in T))
            if w in walls:
                j,c=walls.pop(w);assert c==-s
                adj[i].append((j,s,w));adj[j].append((i,-s,w))
            else:walls[w]=(i,s)
    assert not walls
    height={}
    for x,ids in star.items():
        h={ids[0]:0};q=[ids[0]]
        for i in q:
            for j,s,f in adj[i]:
                if x not in f:continue
                if j not in h:h[j]=h[i]+s;q.append(j)
                else:assert h[j]==h[i]+s
        assert len(ids)==len(h)
        height[x]=h
    # Lift along the star from x's reference simplex to i and back to y's.
    E=defaultdict(dict)
    for i,r in enumerate(rows):
        for x,y in C(r[:5],2):
            z=height[x][i]-height[y][i]
            assert E[x].setdefault(y,z)==z and E[y].setdefault(x,-z)==-z
    root=next(iter(E));p={root:0};q=[root];D=0
    for x in q:
        for y,z in E[x].items():
            if y not in p:p[y]=p[x]+z;q.append(y)
            else:D=math.gcd(D,p[x]+z-p[y])
    assert D==10 and len(p)==len(E)
    A={x:[(y,(p[x]+z-p[y])//D) for y,z in edges.items()] for x,edges in E.items()}
    # Every nonzero loop includes an edge with nonzero winding in this gauge.
    best=11
    for x in A:
        if not any(z for y,z in A[x]):continue
        q=deque([(x,0,0)]);seen={(x,0)}
        while q:
            i,n,l=q.popleft()
            if l+1>=best:break
            for j,z in A[i]:
                if j==x and abs(n+z)==1:best=l+1;break
                if (j,n+z) not in seen:seen.add((j,n+z));q.append((j,n+z,l+1))
    assert best in (9,10)
    return best
def main():
    results=[]
    for name in ['w0w0_on','w1w0_on','w0w1_on','w1w1_on']:
        g=list(csv.reader(open(name+'.geom')))
        cnt=Counter()
        with open(name+'.bin','rb') as f:
            for sw in range(20,1501,20):
                k,n=struct.unpack('<ii',f.read(8));assert k==sw
                P=recover(list(struct.iter_unpack('<15h',f.read(30*n))))
                S=int(any(int(g[sw//10][i]) for i in [8,9,11]))
                if 'w0_' in name:assert P==10
                cnt[P,S]+=1
                results.append(dict(name=name,sweep=sw,period=P,contact=S))
        assert P==int(next(r['period'] for r in csv.DictReader(open('window_results.csv')) if r['stem']==name+'_1500'))
        print(name,cnt,flush=True)
    # Original large excursion. Compare the intrinsic reconstruction to the exact guard.
    with open('s_spread_on.bin','rb') as f:
        for sw in range(20,6001,20):
            k,n=struct.unpack('<ii',f.read(8));assert k==sw
            data=f.read(30*n)
            if 100<=k<=1420:
                assert recover(list(struct.iter_unpack('<15h',data)))==10
    prev.save('intrinsic.csv',results)
if __name__=='__main__':main()
