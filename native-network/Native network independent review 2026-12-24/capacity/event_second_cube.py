"""All disjoint port subsets of the seam choices. Test all orders by induction."""
from event_second import *
def run():
    weights=Counter(j for k,r,j in up[en])
    summary=Counter()
    for c,sw,add,back in getdata():
        s=B[c];D=adj(s);rows=list(find(D))
        def support(m):
            return {m[0],m[2],D[m[:2]][0],D[m[2:4]][0]}
        options=[[m for m,t,_ in sw if support(m)<=mid] for z,mid in rows]
        ms=sorted(set().union(*map(set,options)))
        update=[]
        for m in ms:
            Y=switched(s,m)
            update.append({k:a for k,a in Y.items() if a!=D[k]})
        clash=[(i,j) for i,j in combinations(range(len(ms)),2) if update[i].keys()&update[j].keys()]
        good={0:data(D)};result=Counter();fail=[]
        for x in range(1,1<<len(ms)):
            if any(x>>i&1 and x>>j&1 for i,j in clash):continue
            ids=[i for i in range(len(ms)) if x>>i&1]
            A=D.copy()
            for i in ids:A.update(update[i])
            if all(len({A[a,r][0] for r in range(4)})==4 for a in range(30)):
                v=data(A)
                if v and all((x^(1<<i)) in good and ok(good[x^(1<<i)],ms[i]) and ok(v,ms[i]) for i in ids):
                    good[x]=v;result[len(ids),'pass']+=1;continue
            result[len(ids),'fail']+=1
            if not fail:fail.append(ids)
        summary[len(ms),len(clash),bool(fail)]+=1
        if c in weights or fail:
            print(c,len(ms),'clash',clash,'all compatible incl empty',sum(result.values())+1,'pass incl empty',len(good),'largest pass',max(x.bit_count() for x in good),'first fail',fail,flush=True)
    print('all 154 by #moves,#clashes,any failure',summary)
if __name__=='__main__':run()
