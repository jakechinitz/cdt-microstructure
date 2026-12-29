from incidence import *
def check(p):
    excess=Counter();walls=set();link=defaultdict(set)
    for line in p.read_text().splitlines():
        v=list(map(int,line.split()));s=v[:5];T={tuple(sorted(e)) for e,x in zip(C(s,2),v[5:]) if x}
        if len(T)==1:excess[tuple(sorted(set(s)-set(next(iter(T)))) )]+=1
        for q in C(sorted(s),3):
            if not T.isdisjoint(C(q,2)):continue
            edge=tuple(sorted(set(s)-set(q)))
            link[q].add(edge)
            for a in edge:
                t=tuple(sorted(q+(a,)))
                if T.isdisjoint(C(t,2)):walls.add(t)
    usage=Counter(f for t in walls for f in C(t,3))
    for q,pairs in link.items():
        d=Counter(x for e in pairs for x in e)
        assert set(d.values())=={2}
        blue={x for x in d if tuple(sorted(q+(x,))) in walls}
        assert sum((a in blue)!=(b in blue) for a,b in pairs)==4
        assert len(blue)==usage[q]==2+excess[q]
        assert sum(a in blue and b in blue for a,b in pairs)==excess[q]
    return len(link)
if __name__=='__main__':
    rows=list(csv.DictReader(open('incidence.csv')))
    print('triangle instances',sum(check(old/(r['web']+'.txt')) for r in rows))
    logs=[]
    for p in sorted(old.glob('r*.geom')):
        rows=list(csv.reader(open(p)))
        for r in rows:
            m,*tail=map(int,r[7:11])
            assert 4*(2*m+sum(tail))//2-2*int(r[13])==m
        logs.append(dict(web=p.stem,checks=len(rows),passes=sum(int(r[7])==0 for r in rows),first_fail=next(r[0] for r in rows if int(r[7])>0),last_excess=rows[-1][7]))
    with open('logcheck.csv','x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=logs[0]);w.writeheader();w.writerows(logs)
    print('total',sum(r['checks'] for r in logs),'passes',sum(r['passes'] for r in logs))
