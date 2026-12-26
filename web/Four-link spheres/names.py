# carry the four family names around every edge of space. Crossing the wall opposite a corner of colour c+1 swaps the names of the two steps that meet there.
import itertools,collections,glob
def run(T,col,name):
    face={}
    for i,t in enumerate(T):
        for c in range(4): face.setdefault((c,)+tuple(t[k] for k in range(4) if k!=c),[]).append(i)
    nb=[[0]*4 for _ in T]
    for k,l in face.items():
        a,b=l;nb[a][k[0]]=b;nb[b][k[0]]=a
    bad=collections.Counter();tot=collections.Counter();seen=set()
    for i,t in enumerate(T):
        for c,d in itertools.combinations(range(4),2):      # go round the edge that lacks colours c,d
            e=tuple((k,t[k]) for k in range(4) if k not in (c,d))
            if e in seen: continue
            seen.add(e);n=[0,1,2,3];x=i;s=0             # n[k] = name of the step colour k -> k+1
            while True:
                w=(c,d)[s%2];x=nb[x][w];n[w-1],n[w]=n[w],n[w-1];s+=1
                if x==i and s%2==0: break
            kind='next' if (d-c)%4==2 else 'opp'          # missing colours opposite -> edge joins opposite colours
            kind='opposite-colour' if (d-c)%4==2 else 'next-colour';tot[kind,s]+=1;bad[kind,s]+=n!=[0,1,2,3]
    print(name,{k:(v,'names mixed' if bad[k] else 'names kept') for k,v in sorted(tot.items())})
# flat web, 4 wide
n=4;T=[]
for x in itertools.product(range(n),repeat=3):
    for p in itertools.permutations(range(4)):
        v=[0]*4;y=list(x)+[-sum(x)]
        if True:
            q=[None]*4;z=list(y)
            for s in range(4):
                q[s]=(z[0]%n,z[1]%n,z[2]%n);z[p[s]]+=1
            T.append(tuple(q))
run(T,None,'flat box   ')
for f in sorted(glob.glob('web_*.txt')): run([tuple(map(int,l.split())) for l in open(f)],None,f)
