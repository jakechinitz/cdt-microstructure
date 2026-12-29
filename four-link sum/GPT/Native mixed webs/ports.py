from ideals import *
def vec(i,s=1):return tuple(int(j==i)*s for j in range(4))
def pat(w,i):
    return (sum(1<<f for j,f in w.pv[i]),sum(1<<f for j,f in w.nb[i]))
def around(a,b,R):
    assert a&b&1
    sites=[O]+[vec(f,s) for s,k in [(-1,a),(1,b)] for f in (1,2,3) if k>>f&1]
    w=Web([(0,sites)],R,missing_corner=True)
    P=w.pieces()
    assert pat(w,w.ix[O,vec(0)])==(a,b)
    q,r=w.isok(P)
    z=dict(A=a,B=b,R=R,invalid=int((~(q&r)).sum()),verified=False,cost=None,pieces=len(P))
    if not z['invalid']:
        h=analyze(w,P,P)
        z.update(verified=True,cost=h['cost'])
    return z
def pclass(a,b):
    return min((move(a,p),move(b,p)) for p in perms)
def sheetclass(a,b):
    return min((move(a,p),move(b,p)) for p in perms if p[0]==0)
if __name__=='__main__':
    pairs=[(a,b) for a in range(16) for b in range(16) if a&b]
    reps=sorted(set(sheetclass(a,b) for a,b in pairs if a&b&1))
    print(len(reps),len(pairs),flush=True)
    rows={}
    with open('port_checks.csv','x',newline='') as out:
        for a,b in reps:
            z=around(a,b,3.4);rows[a,b]=z
            if not out.tell():wr=csv.DictWriter(out,fieldnames=z);wr.writeheader()
            wr.writerow(z);out.flush();print(a,b,z['invalid'],z['verified'],flush=True)
    with open('port_masks.csv','x',newline='') as out:
        wr=csv.writer(out);wr.writerow(['in_mask','out_mask','representative_in','representative_out','permutation','verified'])
        for a,b in pairs:
            for p in perms:
                A,B=move(a,p),move(b,p)
                if (A,B) in rows:
                    wr.writerow([a,b,A,B,''.join(map(str,p)),rows[A,B]['verified']]);break
            else:raise AssertionError
