from edge_move import *
def compare(nt):
    K,T=seed(nt);seed_state=K,T
    allowed=[]
    for e in sorted(T):
        J,U,_=refine(K,T,e)
        if check(J,U)[0]=='ok':allowed.append(e)
    rows=[]
    for label in ['one','spread']:
        K,T=seed_state
        active=allowed.copy();stack=[]
        for j in range(32):
            i=0 if label=='one' else j%len(active)
            a,b=active[i]
            K,T,m=refine(K,T,(a,b));stack.append(m)
            active[i]=edge(b,m)
            assert check(K,T)[0]=='ok'
        z=observables(K,T)
        print(nt,label,z)
        rows.append(dict(nt=nt,rule=label,sites=len(allowed),**z))
        while stack:K,T=inverse(K,T,stack.pop())
        assert (K,T)==seed_state
    assert abs(rows[0]['lnW']-rows[1]['lnW'])<1e-10
    return rows
if __name__=='__main__':
    with open('equal_volume.csv','x',newline='') as out:
        for n in (4,7):
            for r in compare(n):
                if not out.tell():wr=csv.DictWriter(out,fieldnames=r);wr.writeheader()
                wr.writerow(r)
