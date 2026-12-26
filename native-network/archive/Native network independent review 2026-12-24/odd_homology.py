"""Signed boundary calculations over odd prime fields for cage moves."""
from matching_topology import *
def rankp(columns,p):
    piv={}
    for col in columns:
        v={k:w%p for k,w in col.items() if w%p}
        while v:
            k=max(v)
            if k not in piv:
                a=pow(v[k],-1,p)
                piv[k]={i:w*a%p for i,w in v.items()}
                break
            a=v[k]
            for i,w in piv[k].items():
                b=(v.get(i,0)-a*w)%p
                if b:v[i]=b
                else:v.pop(i,None)
    return len(piv)
def face_boundary(v):
    # Orient each hinge from the A sublattice of cage vertices to B.
    from cage_check import edges,m,edge
    ee=Join(128*12);vv=Join(128*10)
    for ix,val in enumerate(v):
        a,r=divmod(ix,4);b,g=divmod(val,12);b+=64
        vs,es=maps[r,g]
        for x,y in es:ee.glue(12*a+x,12*b+y)
        for x,y in vs:vv.glue(10*a+x,10*b+y)
    ends={}
    for a in range(128):
        for k,(r,i,j) in enumerate(edges):
            e=ee.find(12*a+k)
            x,y=vv.find(10*a+j),vv.find(10*a+m(r,i))
            if a>=64:x,y=y,x
            assert ends.setdefault(e,(x,y))==(x,y) and x!=y
    faces=[]
    for a in range(64):
        for r in ports:
            q=[i for i in ports if i!=r];f=Counter();d=Counter()
            for i in range(3):
                # T(q_i) -> M(r,q_{i+2}) -> T(q_{i+1})
                for j,sign in [(q[i],1),(q[(i+1)%3],-1)]:
                    e=ee.find(12*a+edge(r,q[(i+2)%3],j))
                    f[e]+=sign
                    x,y=ends[e];d[x]-=sign;d[y]+=sign
            assert all(x==0 for x in d.values())
            faces.append(f)
    return faces
def circuits(v):
    adj,codes=unpack(v);nxt=[];cross=[]
    for k in range(128):
        for h,(i,j,l) in enumerate(tri):
            r=6-i-j-l;b=adj[k][r];g=codes[k][r]
            nxt.append(24*b+advance[g][h])
            cross.append((4*k+r,1) if k<64 else (4*b+rot[g][r],-1))
    seen=set();out=[]
    for x in range(len(nxt)):
        if x in seen:continue
        y=x;col=Counter();d=Counter()
        while y not in seen:
            seen.add(y);e,s=cross[y];col[e]+=s
            d[e//4]-=s;d[64+v[e]//12]+=s
            y=nxt[y]
        assert x==y and all(w==0 for w in d.values())
        out.append(col)
    return out
def check(v,fields=(2,3,5)):
    V,E,X,bad,L=links(v)
    assert not bad
    cols=face_boundary(v);loops=circuits(v)
    result=tuple(E-V+1-rankp(cols,p) for p in fields)
    assert result==tuple(129-rankp(loops,p) for p in fields)
    return result
if __name__=='__main__':
    f=flat_raw()
    print('b1 modulo 2,3,5, flat',check(f))
    for k,v in moves(f):
        if k=='turn':print(k,check(v))
    for ix,v in enumerate(triples(f)):
        if ix in (1417,1457):
            print(ix,links(v),check(v),[(divmod(i,4),a//12,b//12,rot[b%12]) for i,(a,b) in enumerate(zip(f,v)) if a!=b])
