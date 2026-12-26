"""Loop-length witnesses for the Q.11 single positive transfer test."""
from cage_check import links,flat_raw,rot,inv,unpack,moves,tri,Counter
from growth import advance
def histogram(v):
    a,c=unpack(v)
    nxt=[24*a[k][6-i-j-l]+advance[c[k][6-i-j-l]][h] for k in range(len(a)) for h,(i,j,l) in enumerate(tri)]
    done=set();H=Counter()
    for x in range(len(nxt)):
        if x in done:continue
        y=x;L=0
        while y not in done:done.add(y);L+=1;y=nxt[y]
        assert x==y
        H[L]+=1
    assert all(u%2==0 for u in H.values()) and sum(k*u for k,u in H.items())==3072
    return tuple(sorted((k,u//2) for k,u in H.items()))
f=flat_raw()
print("Flat",histogram(f))
for q,h in [(3,1),(3,3),(3,7),(2,0)]:
    v=f.copy()
    assert rot[h][2]==q
    v[2],v[4+q]=v[4+q]+h,v[2]+rot.index(inv[h])
    print('A0 p2, A1 q',q,'h',h,'hist',histogram(v),'geometry',links(v,500))
totals=Counter((k,links(v)[2],histogram(v)) for k,v in moves(f))
assert sum(totals.values())==332
for (kind,x,spec),count in sorted(totals.items()):print(kind,'chi',x,spec,'count',count)
