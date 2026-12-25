exec(open('/tmp/pairs/lib2.py').read());import time;t0=time.time()
L0,u0,L1,m1,u1,n2,A,n1=pickle.load(open('/tmp/begin/begin.pkl','rb'));pl=pickle.load(open('/tmp/lock/small.pkl','rb'))
def chk(nm,W_,cap=99999):
    c=Counter();bad=0
    for s in W_:
        lid,E=loopid(s);mv=moves(s);mv=mv if len(mv)<cap else random.Random(1).sample(mv,cap)
        for m in mv: z=swp(s,m);e=shared(s,z,m,lid);d=nloops(z)-E;bad+=d!=2*e-6;c[e,d]+=1
    print(nm,'swaps',sum(c.values()),'law broken',bad,dict(sorted(c.items())))
chk('20 sphere',L1.values());chk('26 torus',pl[1].values());chk('irregular 632',[load('/tmp/irr/a5')],150);chk('grown 2008',[pickle.load(open('/tmp/event/tmp_zero_4.pkl','rb'))],40)
idg=PERM.index((0,1,2,3));pair={(0,p):(0,idg) for p in range(4)};P,t=points(pair)
print('one pair: points',len(set(P.values())),'loops',nloops(pair),'closed',closed(pair),'holes',holes(pair),'corners per point',dict(Counter(t[p] for p in set(P.values()))),'total bend',nloops(pair)-4)
a=[]
for gs in itertools.product(range(12),repeat=0): pass
# how many of the 12 x 3 x 3 x 3 ways to join two cells on all four faces are closed? face p to face g(p)
ok_=0;tot=0
for g in itertools.product(range(12),repeat=4):
    if len({PERM[g[p]][p] for p in range(4)})<4: continue
    tot+=1
    if g[0]!=idg: continue
    s={(0,p):(0,g[p]) for p in range(4)}
    if closed(s): ok_+=1
print('ways to join a pair on four faces',tot,'closed ones with the first map fixed',ok_,'%.0fs'%(time.time()-t0))
