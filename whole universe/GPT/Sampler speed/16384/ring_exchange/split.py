from ring import *
def side(A,d,S,x):
 L=[frozenset(a)-{x} for a in A if x in a]
 walls=defaultdict(list)
 caps=defaultdict(set)
 for i,a in enumerate(L):
    for v in a:walls[a-{v}].append(i)
 for f in walls:
    w=[u for u in f if d[x,u]]
    if len(w)==1:
        a=w[0];p,q=f-{a}
        if d[p,q]==0 and d[p,a]==d[q,a]==d[x,a]:caps[min(p,q),max(p,q),d[x,a]].add(a)
 G=defaultdict(set)
 for p,q,h in caps:
    if caps.get((p,q,-h)):G[p].add(q);G[q].add(p)
 return L,walls,caps,G
def loops(G,cap):
 def sub(seq):
    a=seq[0];u=seq[-1]
    for v in G[u]:
        if v==a and len(seq)>2 and seq[1]<seq[-1]:yield seq
        if len(seq)<cap and v>a and v not in seq:yield from sub(seq+[v])
 for a in G:yield from sub([a])
def splits(A,d,S,x,cap=3):
 L,W,C,G=side(A,d,S,x)
 adj=[{} for a in L]
 for f,(i,j) in W.items():adj[i][j]=adj[j][i]=f
 for cycle in loops(G,cap):
    sides=[tuple(sorted(e)) for e in zip(cycle,cycle[1:]+cycle[:1])]
    top,bot=[set.intersection(*(C[p,q,h] for p,q in sides)) for h in [1,-1]]
    for a in top:
     for b in bot:
        F={frozenset((p,q,v)) for p,q in sides for v in (a,b)}
        q=[0];seen={0}
        for i in q:
            for j,f in adj[i].items():
                if f not in F and j not in seen:q.append(j);seen.add(j)
        if len(q)==len(L):continue
        small=seen if len(q)<=len(L)/2 else set(range(len(L)))-seen
        if len(small)<=len(F):continue
        both=set(cycle)|{a,b}
        # intersection of the two sides must be exactly the separator including all subfaces
        if any(not any(t&both<=f for f in F) for t in L if len(t&both)>1):
            def pieces(I):return {frozenset(g) for i in I for n in (2,3) for g in pairs(L[i]&both,n)}
            common=pieces(small)&pieces(set(range(len(L)))-small)
            if any(not any(g<=f for f in F) for g in common):continue
        yield len(small)-len(F),cycle,a,b,small,L,F
if __name__=='__main__':
 for t in times:
    raw,A,d,S,D=load(t);x=max(D,key=D.get)
    R=sorted(splits(A,d,S,x,int(sys.argv[1])),key=lambda r:-r[0])
    print(t,x,D[x],len(R),[r[:2] for r in R[:4]],flush=True)
