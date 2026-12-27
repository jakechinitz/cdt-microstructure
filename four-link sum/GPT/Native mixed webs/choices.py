from ideals import *
def alternatives(w,P):
    # Every convex 2->4 flip near the extra events, preserving old edges.
    edges=set(z for p in P for z in comb(p,2))
    nbr=collections.defaultdict(list)
    for p in P:
        for f in comb(p,4):nbr[f].append(p)
    for f,A in nbr.items():
        if len(A)!=2:continue
        union=set(A[0])|set(A[1])
        if not any(any(w.id[i][1]) for i in union):continue
        e=tuple(sorted(union-set(f)))
        if e in edges:continue
        B=[tuple(sorted((*e,*z))) for z in comb(f,3)]
        D=np.abs(det(w.X,B))
        if min(D)<.02 or abs(sum(D)-sum(abs(det(w.X,A))))>1e-9:continue
        a,b=w.isok(B)
        if (a&b).all():yield A,B
if __name__=='__main__':
    with open('choices.jsonl','x') as out:
        for S in [(1,2,3),(1,2,3,4),(1,2),(1,2,4),(1,2,4,8),(1,)]:
            w=Patch(S,3.4);P=w.pieces()
            d=[i for i in range(4) if (1<<i) in S]
            if len(S)==len(d):Q=repair(w,P,d)
            else:
                Q=None
                for r in ([1.15,1.24] if len(S)==3 else [.75]):
                    with contextlib.redirect_stdout(io.StringIO()):Q=fill(w,P,r,1.95,maxsp=4.1,limit=4)
                    if Q:break
            if not Q:print('no solution',S,flush=True);continue
            z=analyze(w,P,Q)
            def save(A,label,u):
                print(S,label,u['cost'],flush=True)
                out.write(json.dumps(dict(S=S,kind=label,old=sorted(set(P)-set(A)),new=sorted(set(A)-set(P)),stats=u))+'\n');out.flush()
            save(Q,'base',z)
            for old,new in alternatives(w,Q):
                T=sorted((set(Q)-set(old))|set(new));zz=analyze(w,P,T)
                if abs(zz['cost']-z['cost'])>1e-7:
                    save(T,'alternative',zz);break
