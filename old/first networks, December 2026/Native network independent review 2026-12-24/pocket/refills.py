"""Check the actual FILL records by gluing polygons, including folds on the rim."""
from geometry import *
from functools import lru_cache

def flip(a,r,b,s,y):
    return b,s,a,r,tuple(F[r][y.index(z)] for z in F[s])
box=flat()
sides={(q[0],q[1]):q for b in box for q in (b,flip(*b))}
def double(n,inside,own):
    both=inside+[(a+n,r,b+n,s,y) for a,r,b,s,y in inside]+[(a,r,a+n,r,F[r]) for a,r in own]
    analyse(both,sphere=True,strict=False)
    V,E,_,_=quotient(inside)
    # Check the boundary is a single sphere with cyclic vertex links.
    stars=defaultdict(list); edges=Counter(); tree=DS()
    for a,r in own:
        for i,x in enumerate(F[r]):
            u=V((a,x));v=V((a,F[r][i-1]))
            tree.join(u,v)
            p,q=[E((a,tuple(sorted((x,F[r][j]))))) for j in (i-1,(i+1)%6)]
            edges[p]+=1
            stars[u].append((p,q))
    assert set(edges.values())=={2} and len({tree(x) for x in stars})==1
    assert len(stars)-len(edges)+len(own)==2
    for star in stars.values():
        t=DS()
        for p,q in star: t.join(p,q)
        assert len({t(p) for p,q in star})==1
@lru_cache(None)
def cut(prefix):
    w=prefix.split(); n=int(w[4]); m=int(w[8]); no=int(w[10])
    z=w.index('pos')
    own=[tuple(map(int,h.split(':'))) for h in w[12:z]]
    def site(k,x,y,z):return k*64+x%4+4*(y%4)+16*(z%4)
    loc=[]; maps=[]
    for item in w[z+1:]:
        *pos,g=item.split(',')
        loc.append(site(*map(int,pos))); maps.append(tuple(map(int,g)))
    assert len(set(loc))==len(loc)==n
    inside=[]; rim={}; outside=[]
    for i,a in enumerate(loc):
        for f in P:
            _,r,b,s,Y=sides[a,maps[i][f]]
            img=[Y[F[r].index(label(maps[i],x))] for x in F[f]]
            if b in loc:
                j=loc.index(b)
                inv=tuple(maps[j].index(k) for k in P)
                if i<j: inside.append((i,f,j,inv[s],tuple(label(inv,x) for x in img)))
            else:
                h=10+own.index((i,f))
                rim[h]=(b,s,tuple(img))
    double(n,inside,own)
    outside=list(dict.fromkeys(rim[10+k][0] for k in range(len(own))))
    assert len(rim)==len(own) and len(outside)==no
    keep=[t for t in box if t[0] not in loc and t[2] not in loc]
    return n,m,no,own,inside,rim,outside,keep
def run(line):
    prefix,glue=line.split(' glue ')
    n,m,no,own,inside,rim,outside,keep=cut(prefix)
    cap=inside.copy(); full=keep.copy(); folds=0
    def side(a,f,close):
        if f<10:
            assert no<=a<no+m
            return (n if close else 128)+a-no,f,F[f]
        assert rim[f][0]==outside[a]
        if close:
            c,r=own[f-10];Y=F[r]
        else: c,r,Y=rim[f]
        return c,r,tuple(Y[(1-i)%6] for i in range(6))
    gl=glue.split()
    assert int(gl[0])==len(gl)-1
    for item in gl[1:]:
        a,r,b,s,h=map(int,item.split(','))
        folds+=r>=10 and s>=10
        for close,bonds in [(True,cap),(False,full)]:
            x,i,U=side(a,r,close);y,j,W=side(b,s,close)
            bonds.append((x,i,y,j,tuple(W[(1+h-U.index(t))%6] for t in F[i])))
    assert len(full)==2*(128-n+m) and len(cap)==2*(n+m)
    # The comparison sphere can have repeated neighbours or same-cell pairings.
    analyse(cap,sphere=True,strict=False)
    v,h,l,p,c=analyse(full)
    assert l=={4:v}
    return (n,m,sum(h.values())-len(full)),folds,p,c,max(h)

if __name__=='__main__':
    stats=defaultdict(list)
    for k in [6,7]:
        lines=(moves/f'refill{k}_found.txt').read_text().splitlines()
        assert [tuple(map(int,x.split()[2:])) for x in lines[:4]]==F
        for i,line in enumerate(lines,1):
            if line.startswith("FILL"):
                try: key,*data=run(line)
                except Exception:
                    print('failed at',k,i)
                    raise
                stats[key].append(data)
    print('old,new,loop excess | rows | rim folds | pinched faces | cells with repeated vertices | max order')
    for key,rows in sorted(stats.items()):
        print(key,len(rows),[(min(v),max(v)) for v in zip(*rows)],'all faces embedded',sum(p==0 for f,p,c,h in rows))
