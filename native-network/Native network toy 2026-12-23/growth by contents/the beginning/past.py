import sys,time,pickle
src=open('/tmp/lock/rule.py').read().split("f0=load('f2x2x2')")[0];exec(src)
sys.path.insert(0,'/tmp/begin')
def aut(s): # symmetries: flags that look the same
    n=len(s)//4;return 48*n//len(np.unique(flags(s)))
ks=open('/tmp/lock/rule.py').read();body=ks[ks.index("def key("):ks.index("f0=load(")].replace("def key(","def flags(").replace("return hashlib.md5(np.sort(h).tobytes()).hexdigest()[:12]","return h").split("def swp")[0];exec(body)
s0=load('/tmp/begin/w10_10.txt');pock={(a,p):(b,g) for a,p,b,g in inn}
print('smallest web: symmetries',aut(s0),'legal swaps',len(moves(s0)))
# is it the pocket, closed? remove any one joining and compare
closed=dict(pock);closed[oa]=(ob[0],PERM.index(Kt)) if PERM[PERM.index(Kt)][oa[1]]==ob[1] else None
if closed[oa] is None: closed[oa]=(ob[0],[g for g in range(12) if PERM[g][oa[1]]==ob[1]][0]);
ks_=[key({**closed,oa:(ob[0],g)}) for g in range(12) if PERM[g][oa[1]]==ob[1]];print('pocket with its open face closed is the smallest web:',key(s0) in ks_)
def level(reps,full,tmax):
    cls=dict(reps);todo=list(reps);mv={};t0=time.time()
    while full and todo:
        if time.time()-t0>tmax: print('  time limit');break
        c=todo.pop();s=cls[c];L=[]
        for m in moves(s):
            z=swp(s,m);d=key(z);L.append((m,d));
            if d not in cls: cls[d]=z;todo.append(d)
        mv[c]=L
    return cls,mv
def ups(cls):
    up={};new={}
    for c,s in cls.items():
        L=[]
        for k in s:
            for xk in range(3): z=insert(s,k,xk);d=key(z);L.append((k,xk,d));new.setdefault(d,z)
        up[c]=L
    return up,new
L0={key(s0):s0};u0,n1=ups(L0);L1,m1=level(n1,True,100);u1,n2=ups(L1);print('webs: 10 cells 1, 20 cells %d (from %d by joining), 30 cells reached %d'%(len(L1),len(n1),len(n2)),flush=True)
A={c:aut(s) for d in (L0,L1,n2) for c,s in d.items()}
bend=lambda s:sum(2-x/2 for x in points(s)[1].values() )/2
def bd(s): P,t=points(s);return sum(2-t[p]/2 for p in set(P.values()))/2
print('bends of 20-cell webs',Counter(bd(s) for s in L1.values()),'| after joining only',[bd(s) for s in n1.values()],'| legal swaps',[len(x) for x in m1.values()][:12])
pickle.dump((L0,u0,L1,m1,u1,n2,A,n1),open('/tmp/begin/begin.pkl','wb'))
