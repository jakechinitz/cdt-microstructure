import itertools,collections,sys,numpy as np
P2=list(itertools.combinations(range(5),2))
def load(f):
    K=[];ar={}
    for l in open(f):
        a=list(map(int,l.split()));p=a[:5];K.append(p)
        for (i,j),q in zip(P2,a[5:]):ar[p[i],p[j]]=q;ar[p[j],p[i]]=-q
    return K,ar
def cut(b):
    out=[]
    for y in itertools.product(range(b+1),repeat=4):
        for s in itertools.permutations(range(4)):
            z=list(y);pts=[tuple(z)]
            for e in s:z[e]+=1;pts.append(tuple(z))
            if all(0<=p[0]<=p[1]<=p[2]<=p[3]<=b for p in pts):out.append(pts)
    return out
def fine(K,ar,b,pat):
    F=[];own=[];lev={}
    for c,p in enumerate(K):
        late=[v for v in p if any(ar[u,v]>0 for u in p if u!=v)];early=[v for v in p if v not in late]
        o=sorted(early)+sorted(late);k=len(early)
        for pts in pat:
            s=[]
            for y in pts:
                n=[y[0],y[1]-y[0],y[2]-y[1],y[3]-y[2],b-y[3]]
                v=tuple(sorted((o[i],n[i]) for i in range(5) if n[i]));s.append((v,sum(n[k:])))
            F.append(s);own.append(c)
    return F,own
def study(f,b,pat):
    K,ar=load(f);n=len({v for p in K for v in p});M=len(K)
    typ=lambda s:len(set(s)) # unused
    def lateN(p):return sum(any(ar[u,v]>0 for u in p if u!=v) for v in p)
    A=sum(lateN(p) in(1,4) for p in K);B=M-A
    F,own=fine(K,ar,b,pat);ids={}
    C=[];L=[]
    for s in F:
        C.append(tuple(ids.setdefault(v,len(ids)) for v,_ in s));L.append({ids[v]:h for v,h in s})
    Mf=len(C);Af=sum(sorted(collections.Counter(l.values()).values())==[1,4] for l in L);nf=len(ids)
    c=(b**4-b*b)//2
    ok=(Mf==b**4*M and nf*24==24*b*b*n+(b**4-b*b)*M and Af==b*b*A+c*M)
    adj=set();walls=collections.defaultdict(list);tri=collections.defaultdict(list)
    for i,s in enumerate(C):
        for x,y in itertools.combinations(s,2):adj.add((x,y));adj.add((y,x))
        for w in itertools.combinations(sorted(s),4):walls[w].append(i)
        l=L[i]
        for t in itertools.combinations(sorted(s),3):
            if l[t[0]]==l[t[1]]==l[t[2]]:tri[t].append(i)
    H=collections.Counter()
    bad=0
    for w,st in walls.items():
        if len(st)!=2:bad+=1;continue
        a_,b_=st;la,lb=L[a_],L[b_];ins=own[a_]==own[b_];lv=[la[v] for v in w]
        if len(set(lv))==1:H['28',ins]+=1;continue
        x=next(v for v in C[a_] if v not in w);y=next(v for v in C[b_] if v not in w)
        # the same band on both sides? compare levels through the wall
        same=all(la[v]==lb[v] for v in w) or len({la[v]-lb[v] for v in w})==1
        if not same:bad+=1;continue
        sh=la[w[0]]-lb[w[0]]
        if (x,y) in adj or la[x]==lb[y]+sh:continue
        H['24',ins]+=1
    for t,st in tri.items():
        if len(st)!=4:continue
        sp=set();tm=collections.Counter()
        for i in st:
            h=L[i][t[0]]
            for v in C[i]:
                if v in t:continue
                if L[i][v]==h:sp.add(v)
                else:tm[v,L[i][v]-h]+=1
        if len(sp)==2 and len(tm)==2 and set(tm.values())=={2}:
            x,y=sp
            if (x,y) not in adj:H['46',len({own[i] for i in st})==1]+=1
    T3=collections.defaultdict(list)
    for i,q in enumerate(C):
        for t in itertools.combinations(sorted(q),3):T3[t].append(i)
    for t,st in T3.items():
        if len(st)!=3:continue
        o=sorted({v for i in st for v in C[i]}-set(t))
        if len(o)!=3 or tuple(o) in T3:continue
        i=st[0];l=dict(L[i]);z=next(v for v in o if v not in l);j=next(j for j in st if z in C[j]);l[z]=L[j][z]+L[i][t[0]]-L[j][t[0]]
        if len({l[v] for v in o})==1 or len(set(l.values()))!=2:continue
        good=True
        for m in t:
            q=[v for v in list(t)+o if v!=m]
            h=[l[v] for v in q]
            if len(set(h))!=2:good=False
            for lvl in set(h):
                g=tuple(sorted(v for v in q if l[v]==lvl))
                if len(g)==4 and g not in walls:good=False
                if len(g)==3 and g not in T3:good=False
        if good:H['33',len({own[i] for i in st})==1]+=1
    return n,A,B,ok,bad,H
import math
for b in(2,3):
    pat=cut(b);rows=[];Hs=[]
    fs=['c%d.txt'%i for i in range(1,9)] if b==2 else ['c1.txt','c2.txt','c7.txt','c3.txt','c8.txt']
    for f in fs:
        n,A,B,ok,bad,H=study(f,b,pat);rows.append((n,A,B));Hs.append(H)
        print('b',b,f,'n A B',n,A,B,'| pieces per parent',len(pat),'| GPT counts',('MATCH' if ok else 'DIFFER'),'bad walls',bad,dict(('%s %s'%(k[0],'in' if k[1] else 'edge'),v) for k,v in sorted(H.items())))
    X=np.array(rows,float);res={}
    for k in('28','24','46','33'):
        for where in('inside','all'):
            y=np.array([h[k,True]+(h[k,False] if where=='all' else 0) for h in Hs],float)
            co,_,_,_=np.linalg.lstsq(X,y,rcond=None);r=np.abs(X@co-y).max()/y.mean() if y.mean() else 0
            res[k,where]=co;print('  %s %-6s places = %.2f n %+.2f A %+.2f B   (worst miss %.1f%%)  p-q = %+.2f'%(k[0]+'->'+k[1],where,*co,100*r,co[1]-co[2]))
    for mu in(.8,.88,1.0):
        w={'33':math.log(2),'28':math.log(1+4*math.exp(-6*mu)),'24':math.log(1+math.exp(-2*mu)),'46':math.log(1+math.exp(-2*mu))}
        for where in('inside','all'):
            d={k:-w[k]*(res[k,where][1]-res[k,where][2]) for k in w}
            print('  mu %.2f %-6s change in Delta: 2-8 %+.3f  2-4 %+.3f  4-6 %+.3f  3-3 %+.3f  total %+.3f'%(mu,where,d['28'],d['24'],d['46'],d['33'],sum(d.values())))
