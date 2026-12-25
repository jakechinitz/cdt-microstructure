# Independent: cut the flat piece out of a flat box, paste the new filling in, recount tears, tunnels, loops.
import sys,numpy as np
sys.argv=[sys.argv[0]]+sys.argv[1:]
import verify as Vf
from verify import FACE,M,PERM,analyse,flat
Vf.parse('d14','none')
from collections import Counter,defaultdict
TAU={0:1,1:0,2:2,3:3}
D=[(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
def run(line,L):
    n=L**3;w=line.split();i=w.index('own');j=w.index('pos');g=w.index('glue');k0=int(w[4]);knew=int(w[8]);no=int(w[10])
    own=[tuple(map(int,x.split(':'))) for x in w[i+1:j]];pos=[];R=[]
    for x in w[j+1:g]:
        q=x.split(',');pos.append(tuple(map(int,q[:4])));R.append([int(c) for c in q[4]])
    gl=[tuple(map(int,x.split(','))) for x in w[g+2:]]
    nb=lambda c,p:(1-c[0],)+tuple(c[1+z]+(-1 if c[0] else 1)*D[p][z] for z in range(3))
    idx=lambda c:c[1]%L+L*(c[2]%L+L*(c[3]%L))
    out=[];
    for c,f in own:
        o=nb(pos[c],R[c][f])
        if o not in out: out.append(o)
    assert len(out)==no
    ownc=[out.index(nb(pos[c],R[c][f])) for c,f in own]
    kind={o:out[o][0] for o in range(no)};todo=list(gl)
    while todo:
        r=[]
        for e in todo:
            a,_,b,_,_=e
            if a in kind: assert kind.get(b,1-kind[a])==1-kind[a];kind[b]=1-kind[a]
            elif b in kind: kind[a]=1-kind[b]
            else: r.append(e)
        assert len(r)<len(todo);todo=r
    old={(p[0],idx(p)) for p in pos};assert len(old)==k0
    s={k:v for k,v in flat(L).items() if (0,k[0]) not in old and (1,v[0]) not in old}
    name={o:(out[o][0],idx(out[o])) for o in range(no)};c=[n,n]
    for x in sorted(kind):
        if x>=no: name[x]=(kind[x],c[kind[x]]);c[kind[x]]+=1
    def put(o1,p1,o2,p2,G): # G maps corner labels of o1 to o2
        if name[o1][0]==1: o1,p1,o2,p2=o2,p2,o1,p1;H=[0]*4;[H.__setitem__(G[t],t) for t in range(4)];G=H
        key=(name[o1][1],p1);assert key not in s and G[p1]==p2;s[key]=(name[o2][1],PERM.index(tuple(G)))
    lab=lambda x,t:TAU[t] if kind[x]==1 else t
    mid=lambda f,m:[z for z in range(4) if z!=f and M[f][z]==m][0]
    for a,fa,b,fb,sh in gl:
        if fa<10 and fb>=10: a,fa,b,fb=b,fb,a,fa
        G=[None]*4
        if fa<10:
            G[lab(a,fa)]=lab(b,fb)
            for i in (0,2,4): G[lab(a,FACE[fa][i])]=lab(b,mid(fb,FACE[fb][(sh-i+1)%6]))
            put(a,lab(a,fa),b,lab(b,fb),G)
        elif fb<10:   # a = rim, b = new cell
            x,f=own[fa-10];p=R[x][f];G[lab(b,fb)]=p
            for q in (0,2,4): G[lab(b,FACE[fb][q])]=R[x][FACE[f][(q-sh)%6]]
            put(b,lab(b,fb),a,p,G)
        else:
            x1,f1=own[fa-10];x2,f2=own[fb-10];p1=R[x1][f1];p2=R[x2][f2];G[p1]=p2
            for u in (0,2,4): G[R[x1][mid(f1,FACE[f1][(1-u)%6])]]=R[x2][FACE[f2][(u-sh)%6]]
            put(a,p1,b,p2,G)
    # close up numbering
    A=sorted({a for a,_ in s});B=sorted({b for b,_ in s.values()});ia={a:i for i,a in enumerate(A)};ib={b:i for i,b in enumerate(B)};assert len(A)==len(B)
    return k0,knew,analyse({(ia[a],p):(ib[b],g) for (a,p),(b,g) in s.items()})
if __name__=='__main__':
    L=int(sys.argv[2]);res=defaultdict(Counter);bad=0
    for l in open(sys.argv[1]):
        if not l.startswith('FILL'): continue
        try: k0,k1,r=run(l,L)
        except (AssertionError,ValueError) as e: bad+=1;continue
        ok=(not r['torn']) and r['tunnels']==(3,3,3,3) and r['four_distinct_neighbours']
        d=r['loops']-2*r['cells'];res[k0,k1][('legal' if ok else 'NOT legal','extra loops over flat %+d'%d,str(r['lengths']))]+=1
    print("could not paste:",bad)
    for k in sorted(res):
        print("==",k[0],"->",k[1],"cells")
        for x,c in sorted(res[k].items(),key=lambda z:(-z[1]))[:9]: print("  %4d"%c,*x)
