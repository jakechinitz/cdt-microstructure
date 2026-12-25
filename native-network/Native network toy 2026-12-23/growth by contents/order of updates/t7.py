src=open('/tmp/order/t6.py').read().split("print('sphere 20'")[0];exec(src)
c=Counter();old_c=Counter()
for nm,s in L1.items():
    P,_=points(s);N1=nbrs(s,'corrected');o=set(map(canon,moves(s)));pt=lambda m:facepts(P,s,m[:2])|facepts(P,s,m[2:4])
    for x,(f,zf) in enumerate(N1):
        for g,zg in N1[:x]:
            if pt(f)&pt(g) or {f[:2],f[2:4]}&{g[:2],g[2:4]}: continue
            e=dict(zf);e[g[:2]]=zg[g[:2]];e[g[2:4]]=zg[g[2:4]];ok_=okmove(zf,e);kind=(f in o)+(g in o);old_c['%d of the 2 swaps from old rule'%kind,ok_]+=1
            if not ok_:
                n=len(e)//4;ten=all(len({points(e)[0][k,cc,i] for i in range(10)})==10 for k in (0,1) for cc in range(n));dist=all(len({e[a,p][0] for p in range(4)})==4 for a in range(n));c['ten points %s'%ten,'neighbours %s'%dist,'points-loops off by',len(set(points(e)[0].values()))-(nloops(e)-2*n)]+=1
print(dict(c));print(dict(old_c))
