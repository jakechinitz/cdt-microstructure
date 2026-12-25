import sys,time,multiprocessing as mp
src=open('/tmp/face/start.py').read().split("def frow")[0];exec(src)
src2=open('/tmp/begin/past.py').read().split("s0=load(")[0];exec(src2)
s0=next(iter(L0));SM=L0[s0];os.chdir('/tmp/exact');inv_=lambda p:tuple(p.index(i) for i in range(4))
upc=Counter();
for c in L1:
    for _,_,d in u1[c]: upc[c,d]+=1
def kw(s): h=flags(s);return hashlib.md5(np.sort(h).tobytes()).hexdigest()[:12],48*(len(s)//4)//len(np.unique(h))
def cuts(s): # pockets hanging on by two faces
    n=len(s)//4;K=sorted(s);out=[]
    adj={}
    for j,(a,p) in enumerate(K): b=n+s[a,p][0];adj.setdefault(a,[]).append((b,j));adj.setdefault(b,[]).append((a,j))
    for e in range(len(K)): # bridges after removing e
        num={};low={};sz={};st=[(0,-1,iter(adj[0]))];num[0]=low[0]=0;sz[0]=1
        while st:
            v,pe,it=st[-1];ad=False
            for u,j in it:
                if j==e or j==pe: continue
                if u in num: low[v]=min(low[v],num[u])
                else: num[u]=low[u]=len(num);sz[u]=1;st.append((u,j,iter(adj[u])));ad=True;break
            if ad: continue
            st.pop()
            if st:
                w_=st[-1][0];low[w_]=min(low[w_],low[v]);sz[w_]+=sz[v]
                if low[v]>num[w_] and pe>e: 
                    # component below v
                    comp_=set();q=[v]
                    while q:
                        x=q.pop()
                        if x in comp_: continue
                        comp_.add(x);q+=[u for u,j in adj[x] if j not in(e,pe)]
                    out.append((K[e],K[pe],comp_))
    return out
def work(c):
    s=n2[c];P,t=points(s);n=len(s)//4;sw=[]
    os.makedirs('/tmp/face/w%d'%os.getpid(),exist_ok=True);import strain,subprocess
    write_=strain.write;fn='/tmp/face/w%d/t'%os.getpid();write_(s,fn);o=subprocess.run(['/tmp/exact/lm',fn],capture_output=True,text=True).stdout.split('\n')
    for l in o:
        if l: m=tuple(map(int,l.split()));sw.append((m,)+kw(swp(s,m)))
    up=[(k,)+kw(insert(s,k,xk)) for k in s for xk in range(3)]
    dn=[]
    for e1,e2,cp in cuts(s):
        for side in (cp,set(range(2*n))-cp):
            if len(side)!=10: continue
            f1,f2=(facepts(P,s,e1),facepts(P,s,e2));seam=f1&f2
            if len(seam)!=6: continue
            # remove the ten cells: outer A end and outer B end
            oa_=[e for e in (e1,e2) if e[0] not in side];
            if len(oa_)!=1: continue
            A0=oa_[0];B0=[e for e in (e1,e2) if e!=A0][0]
            if s[A0][0]+n not in side or (s[B0][0]+n) in side: continue
            ra={a:i for i,a in enumerate([a for a in range(n) if a not in side])};rb={b:i for i,b in enumerate([b for b in range(n) if b+n not in side])}
            z={(ra[a],p):(rb[b],g) for (a,p),(b,g) in s.items() if a in ra and b in rb};q=PERM[s[B0][1]][B0[1]]
            for g in range(12):
                if PERM[g][A0[1]]!=q: continue
                y=dict(z);y[ra[A0[0]],A0[1]]=(rb[s[B0][0]],g);k=kw(y)[0]
                if (k,c) in upc: dn.append((tuple(seam),k));break
    return c,sw,up,dn
if __name__=='__main__':
    t0=time.time()
    with mp.Pool(2) as p: R=p.map(work,list(n2),chunksize=4)
    pickle.dump(R,open('/tmp/face/layer3.pkl','wb'));print('30-cell webs',len(R),'%.0fs'%(time.time()-t0),'webs with a way back',sum(bool(r[3]) for r in R),'of',len(R),'ways back seen',sum(len(r[3]) for r in R))
