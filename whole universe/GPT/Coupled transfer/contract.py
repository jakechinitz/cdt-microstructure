from validate import *
def maximal(fs):
    kept=[]
    for f in sorted(set(fs),key=len,reverse=True):
        if not any(f<=g for g in kept):kept.append(f)
    return kept
def survey(n):
    stem=n+'_audit_0';K,E,L,W,V,_=verify(stem)
    data=[tuple(map(int,t.split())) for t in Path(stem+'.txt').read_text().splitlines()]
    B={keyz(row[:5]):int(b) for row,b in zip(data,phase(data))}
    def d(x,y):return E[x,y] if x<y else -E[y,x]
    def w(x,y):return L[x,y] if x<y else -L[y,x]
    star=defaultdict(set)
    for k in K:
        for x in k:star[x].add(k)
    near={x:set().union(*g)-{x} for x,g in star.items()}
    data=[]
    for x,y in E:
        if d(x,y):continue
        seam=star[x]&star[y];Z=near[x]&near[y]
        if set().union(*seam)-{x,y}!=Z:continue
        if not all(d(x,z)==d(y,z) and w(x,z)==w(x,y)+w(y,z) for z in Z):continue
        a,b=[maximal(frozenset(Z.intersection(k)) for k in star[v]-seam) for v in (x,y)]
        # Every common face of both vertex links belongs to the edge link.
        link=[frozenset(set(k)-{x,y}) for k in seam]
        if any(not any(p&q<=g for g in link) for p in a for q in b):continue
        sx,sy=[set(B[k] for k in star[v]) for v in (x,y)]
        # Merging two vertices removes one occurrence from each shared interval.
        counts=Counter(B[k] for k in seam)
        if not sx&sy:continue
        data.append((n,x,y,len(seam),len(sx&sy),len(seam)/len(sx&sy),'.'.join(map(str,sorted(sx&sy))),sorted(counts.values())))
    print(n,'edges',len(data),'support and amount',Counter((r[4],r[3]) for r in data).most_common(12),'amount 10-14 and support two',sum(10<=r[3]<=14 and r[4]==2 for r in data))
    return data
if __name__=='__main__':
    a=[r for n in names for r in survey(n)]
    with open('contract.csv','x',newline='') as out:
        w=csv.writer(out);w.writerow(['start','x','y','simplices','support','ratio','bins','counts']);w.writerows(a)
