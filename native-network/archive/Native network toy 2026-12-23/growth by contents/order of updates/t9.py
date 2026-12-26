src=open('/tmp/order/t6.py').read().split("print('sphere 20'")[0];exec(src)
def segs(P,s,k):
    a,r=k;o=[i for i in range(4) if i!=r];pts=[(P[0,a,i],P[0,a,M[r][j]]) for i in o for j in o if i!=j];return {frozenset(x) for x in pts}
# which corner touches which midpoint on a face: use the true cage edges T_i - M_jk with i,j,k different
def edges(P,s,k):
    a,r=k;return {frozenset((P[0,a,i],P[0,a,M[r][j]])) for i in range(4) if i!=r for j in range(4) if j not in (i,r)}
def touch(s,m): P,_=points(s);return len(edges(P,s,m[:2])&edges(P,s,m[2:4])),len(facepts(P,s,m[:2])&facepts(P,s,m[2:4]))
h=Counter()
for s in L1.values():
    o=set(map(canon,moves(s)))
    for m,z in nbrs(s,'corrected'): h['old' if canon(m) in o else 'new',touch(s,m)]+=1
def both(s,m,z): return touch(s,m)[0]>0 and touch(z,m)[0]>0
print('(before) (shared edges, shared points) inside each swap:',dict(h))
far=Counter()
for G_ in (L1,pl[1]):
    for s in G_.values():
        P,_=points(s);N1=[(m,z) for m,z in nbrs(s,'corrected') if both(s,m,z)];pt=lambda m:facepts(P,s,m[:2])|facepts(P,s,m[2:4])
        for x,(f,zf) in enumerate(N1):
            for g,zg in N1[:x]:
                if {f[:2],f[2:4]}&{g[:2],g[2:4]}: continue
                e=dict(zf);e[g[:2]]=zg[g[:2]];e[g[2:4]]=zg[g[2:4]];good=okmove(zf,e) and both(zf,g,e) and both(zg,f,e);far['near' if pt(f)&pt(g) else 'far','same either way' if good else 'breaks']+=1
cnt=[sum(both(q,m,z) for m,z in nbrs(q,'corrected')) for q in list(L1.values())+list(pl[1].values())];cno=[len(moves(q)) for q in list(L1.values())+list(pl[1].values())];print('swaps: old rule',sum(cno),'touching rule',sum(cnt))
print('touching before and after, pairs:',dict(far))
N1=nbrs(W,'old');b=Counter()
for x,(f,zf) in enumerate(N1):
    for g,zg in N1[:x]:
        if {f[:2],f[2:4]}&{g[:2],g[2:4]}: continue
        a1=canon(g) in set(map(canon,moves(zf)));a2=canon(f) in set(map(canon,moves(zg)))
        if a1!=a2: e=dict(zf);e[g[:2]]=zg[g[:2]];e[g[2:4]]=zg[g[2:4]];b['both orders open' if okmove(zf,e) and both(zf,g,e) and both(zg,f,e) else 'still one-way']+=1
print("GPT's one-way pairs under the local rule:",dict(b))
