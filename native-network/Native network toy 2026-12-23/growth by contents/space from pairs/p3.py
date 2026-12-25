exec(open('/tmp/pairs/lib2.py').read());import time;t0=time.time()
idg=PERM.index((0,1,2,3));kinds={}
for g in itertools.product(range(12),repeat=3):
    g=(idg,)+g
    if len({PERM[g[p]][p] for p in range(4)})<4: continue
    s={(0,p):(0,g[p]) for p in range(4)}
    if closed(s):
        P,t=points(s);k=(len(set(P.values())),nloops(s),holes(s),aut(s) if 'aut' in globals() else 0);kinds.setdefault(k,[]).append(s)
for k,v in sorted(kinds.items(),key=str): print('pair: points %d loops %d bend %+d holes %s'%(k[0],k[1],k[1]-4,k[2]),'ways',len(v))
pickle.dump(kinds,open('/tmp/pairs/kinds.pkl','wb'))
# backwards search from the smallest web: which webs of up to 10 cells can the switch reach, breaking pieces off
start=load('/tmp/begin/w10_10.txt')
def allswitch(s,lid):
    K=sorted(s)
    for x,(a,p) in enumerate(K):
        for (a2,p2) in K[x+1:]:
            b,g=s[a,p];b2,g2=s[a2,p2]
            for g3 in range(12): # new map A(p) -> D, port of D fixed; the fourth map follows from the closing rule
                if PERM[g3][p]!=PERM[g2][p2]: continue
                # W = H^-1 Y K^-1 X = 1  ->  Y = H X^-1 K, H: A->B, K: C->D, X: A->D, Y: C->B
                H=PERM[g];K_=PERM[g2];X=PERM[g3];Xi=INV[g3];Y=tuple(H[Xi[K_[i]]] for i in range(4));z=dict(s);z[a,p]=(b2,g3);z[a2,p2]=(b,PERM.index(Y));yield (a,p,a2,p2),z
lv={key(start):start};seen=dict(lv);par={}
def descr(s):
    out=[]
    n=len(s)//4
    for c in comps(s):
        A_=[x for x in c if x<n];B_=[x-n for x in c if x>=n];ra={a:i for i,a in enumerate(A_)};rb={b:i for i,b in enumerate(B_)};q={(ra[a],p):(rb[b],g) for (a,p),(b,g) in s.items() if a in ra};P,_=points(q);out.append((2*len(A_),nloops(q)-4*len(A_),'sphere-like' if holes(q)==(0,0,0,0) else 'holes %s'%(holes(q),)))
    return tuple(sorted(out))
for step in range(1,9):
    nx={};t1=time.time();cnt=Counter()
    for k,s in lv.items():
        lid=loopid(s)[0]
        for m,z in allswitch(s,lid):
            if not closed(z): cnt['not closed']+=1;continue
            d=nloops(z)-nloops(s)
            if d!=2*shared(s,z,m,lid)-6: cnt['law broken']+=1
            kk=key(z)
            if kk not in seen: seen[kk]=z;nx[kk]=z;par[kk]=(k,d)
        if time.time()-t0>230: break
    # keep the webs closest to separate pairs
    rank=sorted(nx.items(),key=lambda q:(-len(comps(q[1])),-nloops(q[1])));lv=dict(rank[:14])
    ds=[descr(z) for z in list(lv.values())[:1]];print('step',step,'new webs',len(nx),dict(cnt),'| most broken up:',len(comps(rank[0][1])) if rank else 0,'pieces',ds[0] if ds else '','%.0fs'%(time.time()-t0),flush=True)
    if not lv or len(comps(rank[0][1]))==5 or time.time()-t0>235: break
pickle.dump((seen,par,rank[0] if rank else None),open('/tmp/pairs/search.pkl','wb'))
