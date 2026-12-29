from validate import *
def scan(n):
    stem=n+'_audit_0'
    K,E,L,W,V,_=verify(stem)
    data=[tuple(map(int,t.split())) for t in Path(stem+'.txt').read_text().splitlines()]
    B={keyz(row[:5]):int(b) for row,b in zip(data,phase(data))}
    def d(x,y):return E[x,y] if x<y else -E[y,x]
    def w(x,y):return L[x,y] if x<y else -L[y,x]
    stars=defaultdict(set);edges=defaultdict(set)
    for k in K:
        for x in k:stars[x].add(k)
        for e in C(k,2):edges[e].add(k)
    grows=[];shrinks=[]
    def site(group):return (len(group),frozenset(B[k] for k in group))
    for (x,y),group in edges.items():
        if d(x,y):continue
        Z=set().union(*group)-{x,y}
        if all(d(x,z)==d(y,z) for z in Z):
            assert all(w(x,z)==w(x,y)+w(y,z) for z in Z)
            grows.append(site(group))
    for m,group in stars.items():
        Z=set().union(*group)-{m}
        for x,y in C(sorted(z for z in Z if not d(m,z)),2):
            if (x,y) in E or any((x in k)==(y in k) for k in group):continue
            if not all(d(m,z)==d(x,z)==d(y,z) for z in Z-{x,y}):continue
            left={keyz(set(k)-{m,x}):k for k in group if x in k}
            right={keyz(set(k)-{m,y}):k for k in group if y in k}
            if left.keys()!=right.keys():continue
            assert all(B[left[t]]==B[right[t]] for t in left)
            assert all(w(x,z)==w(x,m)+w(m,y)+w(y,z) for z in Z-{x,y})
            shrinks.append((m,*site(list(left.values()))))
    valid=[(m,a,b,c) for m,a,b in shrinks for k,c in grows if k==a and not b&c]
    print(n,'grow',len(grows),'shrink',len(shrinks),'vertices',len(set(v[0] for v in shrinks)),'pairs',len(valid),'sizes',Counter(a for m,a,b,c in valid),'distinct donors',len(set(v[0] for v in valid)))
    return [(n,m,a,'.'.join(map(str,sorted(b))),len(b),a/len(b),sum(1 for k,c in grows if k==a and not b&c)) for m,a,b in shrinks]
if __name__=='__main__':
    data=[r for n in names for r in scan(n)]
    with open('edge_sites.csv','x',newline='') as out:
        w=csv.writer(out);w.writerow(['start','vertex','simplices','bins','support','ratio','partners']);w.writerows(data)
