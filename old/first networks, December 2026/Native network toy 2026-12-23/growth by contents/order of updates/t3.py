exec(open('/tmp/order/lib.py').read());import time
os.chdir('/tmp/exact');t0=time.time()
L0,u0,L1,m1,u1,n2,A,n1=pickle.load(open('/tmp/begin/begin.pkl','rb'));W=next(iter(n1.values()))
def rk(M_,p):
    M_=M_.copy()%p;r=0
    for c in range(M_.shape[1]):
        q=np.nonzero(M_[r:,c])[0]
        if len(q)==0: continue
        q=q[0]+r;M_[[r,q]]=M_[[q,r]];M_[r]=M_[r]*pow(int(M_[r,c]),-1,p)%p;o=np.nonzero(M_[:,c])[0];o=o[o!=r];M_[o]=(M_[o]-np.outer(M_[o,c],M_[r]))%p;r+=1
        if r==M_.shape[0]: break
    return r
def holes(s):
    n=len(s)//4;ed=sorted(s);ie={k:j for j,k in enumerate(ed)};back={(b,PERM[g][p]):(a,p) for (a,p),(b,g) in s.items()};seen=set();R=[]
    comp_={0};st=[0];ad={}
    for (a,p),(b,g) in s.items(): ad.setdefault(a,[]).append(n+b);ad.setdefault(n+b,[]).append(a)
    while st:
        for u in ad[st.pop()]:
            if u not in comp_: comp_.add(u);st.append(u)
    if len(comp_)<2*n: return ('split',)
    for c in range(2*n):
        for t in T3:
            x=(c,)+t
            if x in seen: continue
            row=np.zeros(len(ed),np.int64)
            while x not in seen:
                seen.add(x);cc,i,pv,l=x;r=6-i-pv-l
                if cc<n: b,g=s[cc,r];G=PERM[g];row[ie[cc,r]]+=1;x=(n+b,G[r],G[i],G[l])
                else: a,p=back[cc-n,r];G=INV[s[a,p][1]];row[ie[a,p]]-=1;x=(a,p,G[i],G[l])
            R.append(row)
    R=np.array(R);return tuple(len(ed)-(2*n-1)-rk(R,p) for p in (2,3,5,10007))
H0=holes(W);f=allsw(W);old=set(moves(W));cn=Counter();ex=0
for m,z in f:
    isold=m in old or (m[2],m[3],m[0],m[1],m[5],m[4]) in old;cn['old' if isold else 'new',nloops(z)-nloops(W),holes(z)]+=1
print('joined sphere web, holes',H0);[print('   ',k,v) for k,v in sorted(cn.items(),key=str)]
# same count on more webs: how many shape-keeping swaps did my old rule miss?
pl=pickle.load(open('/tmp/lock/small.pkl','rb'))[1]
for nm,G_ in (('sphere 20',L1),('torus 26',pl)):
    a=b=c=0
    for s in list(G_.values())[:12]:
        h=holes(s);o=set(moves(s));E0=nloops(s)
        for m,z in allsw(s):
            iso=m in o or (m[2],m[3],m[0],m[1],m[5],m[4]) in o
            if iso: a+=1;assert holes(z)==h
            elif holes(z)==h: b+=1
            else: c+=1
    print(nm,'webs',min(12,len(G_)),'| old-rule swaps',a,'(all keep the holes) | new swaps that keep the holes',b,'| new swaps that change them',c,'%.0fs'%(time.time()-t0),flush=True)
