"""Check Claude's FACE_CLOCK_RULE with integer rows. A column for each
saved class, no weighting required to test existence of a kernel vector.
"""
from beginning_audit import *
from collections import defaultdict
import math
def getdata():
    raw=(base/'clocks on faces/layer3.pkl').read_bytes()
    allowed=set('TUPLE2 PROTO STOP APPEND SHORT_BINUNICODE EMPTY_LIST TUPLE3 BININT1 MEMOIZE FRAME APPENDS BINGET LONG_BINGET TUPLE MARK'.split())
    assert all(o.name in allowed for o,a,i in pickletools.genops(raw))
    return pickle.loads(raw)
def rows():
    r=getdata()
    names=ix.copy()
    src={**L,**M,**B}
    tbl={c:([(m,j,autos[j]) for m,j in swaps.get(c,[])],[(k,j,autos[j]) for k,_,j in {**U,**up}[c]],[]) for c in [*L,*M]}
    for c,sw,add,back in r:
        tbl[c]=sw,add,back
        for k,z,a in sw+add:names.setdefault(z,len(names))
    print('webs',len(names),'parents',len(tbl))
    assert set(tbl)==set(src)
    counts=Counter();frequencies=Counter()
    for c,(sw,add,back) in tbl.items():
        counts.update(set(names[k] for m,k,a in sw+add))
    for c in names:
        if c not in src:continue
        sw,add,back=tbl[c]
        s=src[c];V,q,faces,_=point(web(s));ff=dict(zip(s,faces))
        me=names[c]
        links=defaultdict(Counter)
        for m,j,_ in sw:
            for k in (m[:2],m[2:4]):links[1,names[j]][ff[k]]+=1
        for k,j,_ in add:links[2,names[j]][ff[k]]+=1
        if c==en:
            seam=frozenset(p for p,v in q.items() if v<1)
            assert len(seam)==6
            links[2,0][seam]+=6
        for slots,j in back:
            seam=frozenset(V((a+kind*15,p)) for kind,a,p in slots)
            assert seam in faces and len(seam)==6
            links[2,names[j]][seam]+=3
            assert sum(z==c for f,m,z in up[j])*autos[c]==3*sum(y==j for _,y in back)*autos[j]
        for a in faces:
            bend=sum(q[p] for p in a)
            rr=[]
            for (kind,j),counter in links.items():
                val=sum(k*len(a&b) for b,k in counter.items())
                if val and j!=me:rr.append((kind,j,val))
            yield me,bend,rr,counts
def build():
    table=[]
    for i,b,rr,counts in rows():table.append((i,b,rr))
    print('face rows',len(table),'destinations by parent count',Counter(counts[j] for j in counts if j>=174))
    return table,counts
def make(table,h5=1,beta=26893):
    # 9,000,000 times each row. t=.514, signed joining strength=-h5/5
    for i,b,links in table:
        row=Counter({i:-45*beta*b})
        for k,j,v in links:
            u=385500*v if k==1 else -100000*h5*v
            row[i]+=u;row[j]-=u
        yield i,{j:r for j,r in row.items() if r}
def reduce(table,counts,h5,beta=26893):
    piv={};mx=0;big=0
    def order(k):return (0,counts[k],k) if k>=174 else (1,0,-k)
    for i,row in make(table,h5,beta):
        if not beta:assert sum(row.values())==0
        while row:
            j=min(row,key=order)
            if j not in piv:
                g=math.gcd(*row.values())
                piv[j]={k:z//g for k,z in row.items()}
                mx=max(mx,len(row));big=max(big,max(abs(z).bit_length() for z in piv[j].values()))
                break
            p=piv[j];a=p[j];b=row[j];g=math.gcd(a,b);a//=g;b//=g
            row={k:r*a for k,r in row.items()}
            for k,s in p.items():row[k]=row.get(k,0)-b*s
            row={k:r for k,r in row.items() if r}
            if row:
                g=math.gcd(*row.values())
                if g!=1:row={k:z//g for k,z in row.items()}
    print('h5',h5,'beta',beta,'rank',len(piv),'parent pivots',sum(k<174 for k in piv),'start row',piv.get(0),'max fill',mx,'max bits',big)
    return piv
if __name__=='__main__':
    table,counts=build()
    for h,b in [(1,26893),(5,26893),(-1,26893),(1,0)]:
        piv=reduce(table,counts,h,b)
        assert bool(0 in piv)==bool(b)
