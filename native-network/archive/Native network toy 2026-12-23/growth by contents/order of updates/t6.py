src=open('/tmp/order/t4.py').read().split("for nm,W_ in")[0];exec(src)
def okmove(z,y,h=True): d=nloops(y)-nloops(z);return legal(y) and d not in (6,-6) and (not h or holes(y)==holes(z))
def study(G_,rule,h,cap=None):
    c=Counter()
    for s in G_:
        P,_=points(s);N1=nbrs(s,rule) if h else [(canon(m),swp(s,m)) for m in moves(s)];pt=lambda m:facepts(P,s,m[:2])|facepts(P,s,m[2:4]);PT=[pt(m) for m,_ in N1]
        pr=[(x,y) for x in range(len(N1)) for y in range(x) if not {N1[x][0][:2],N1[x][0][2:4]}&{N1[y][0][:2],N1[y][0][2:4]}]
        if cap:
            r=random.Random(3);near=[p for p in pr if PT[p[0]]&PT[p[1]]];far=[p for p in pr if not PT[p[0]]&PT[p[1]]];pr=r.sample(near,min(cap,len(near)))+r.sample(far,min(cap,len(far)))
        for x,y in pr:
            (f,zf),(g,zg)=N1[x],N1[y];e=dict(zf);e[g[:2]]=zg[g[:2]];e[g[2:4]]=zg[g[2:4]];k=len(PT[x]&PT[y]);c['share points' if k else 'share no point','same either way' if okmove(zf,e,h) else 'BREAKS']+=1
    return dict(c)
print('sphere 20',study(L1.values(),'corrected',True));print('torus 26',study(pl[1].values(),'corrected',True))
os.chdir('/tmp/exact');print('irregular 632',study([load('/tmp/irr/a5')],'old',False,60),'%.0fs'%(time.time()-t0))
