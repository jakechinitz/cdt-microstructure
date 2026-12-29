from split import *
def good(A,d,S,D):
 NG=defaultdict(set);V=defaultdict(list)
 for a,b in d:NG[a].add(b)
 for s in A:
    s=frozenset(s)
    for v in s:V[v].append(s-{v})
 for (x,y),ids in S.items():
    if d[x,y] or len(ids)<10:continue
    W=NG[x]&NG[y]; F={frozenset(A[i])-{x,y} for i in ids}
    if W!=set.union(*map(set,F)) or any(d[x,u]!=d[y,u] for u in W):continue
    def sub(x,y):
        return {frozenset(p) for f in V[x] if y not in f for n in (2,3,4) for p in pairs(f&W,n)}
    if any(not any(r<=f for f in F) for r in sub(x,y)&sub(y,x)):continue
    yield len(ids),x,y
if __name__=='__main__':
 for t in times[:3]:
    raw,A,d,S,D=load(t);x=max(D,key=D.get)
    L=list(good(A,d,S,D))
    print(t,len(L),sorted(L,reverse=True)[:6],sorted((i for i in L if x in i[1:]),reverse=True)[:4])
