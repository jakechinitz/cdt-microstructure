from segment import *
import random
def graph_parts(K,W,selected):
    skip={t for f in selected for t in C(f,4)}
    adj=[[] for _ in K]
    for t,(x,y) in W.items():
        if t not in skip:adj[x].append(y);adj[y].append(x)
    seen=set();sizes=[]
    for i in range(len(K)):
        if i in seen:continue
        q=[i];seen.add(i)
        for x in q:
            for y in adj[x]:
                if y not in seen:seen.add(y);q.append(y)
        sizes.append(len(q))
    return sorted(sizes,reverse=True)
def sensitivity(row):
    p=Path(row['web']+'.txt')
    K,W,L,sp=mesh(p)
    F=sorted(find(K,W,L,sp))
    def choose(rng):
        rest=F[:];sel=[]
        while rest:
            t=rng.choice(rest) if rng else min(rest,key=lambda f:(sum(not set(f).isdisjoint(g) for g in rest),f))
            sel.append(t);rest=[g for g in rest if set(t).isdisjoint(g)]
        return sel
    g=choose(None);q=graph_parts(K,W,g)
    rng=random.Random(261227)
    alt=[graph_parts(K,W,choose(rng)) for _ in range(200)]
    x=sorted(s[0]/len(K) for s in alt)
    d=dict(stem=row['web'],all=float(row['share']),greedy=q[0]/len(K),disjoint=len(g),greedy_sizes=str(q),alt_min=x[0],alt_median=x[100],alt_max=x[-1],alt_ge_half=sum(t>=.5 for t in x))
    print(row['web'],len(g),*[round(d[k],3) for k in ['all','greedy','alt_min','alt_median','alt_max']],d['alt_ge_half'],flush=True)
    return d
if __name__=='__main__':save('disjoint.csv',[sensitivity(r) for r in csv.DictReader(open('scan_report.csv'))])
