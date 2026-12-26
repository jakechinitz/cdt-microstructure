exec(open('/tmp/order/lib.py').read());import time
os.chdir('/tmp/exact');t0=time.time()
L0,u0,L1,m1,u1,n2,A,n1=pickle.load(open('/tmp/begin/begin.pkl','rb'));W=next(iter(n1.values()))
M0=[m if (m[0],m[1])<(m[2],m[3]) else m for m in moves(W)];print('joined web: swaps by my old rule',len(M0),'all legal ends',all(legal(swp(W,m)) for m in M0))
def perm_apply(s,base,m): # same re-pairing, written with the partners found in the starting web
    a,p,a2,p2=m[:4];z=swp(base,m);t=dict(s);t[a,p]=z[a,p];t[a2,p2]=z[a2,p2];return t
one=two=tot=0
for x,f in enumerate(M0):
    for g in M0[x+1:]:
        F={f[:2],f[2:4]};G={g[:2],g[2:4]}
        if F&G: continue
        tot+=1;z=perm_apply(swp(W,f),W,g);fg=g in moves(swp(W,f)) and True;gf=f in moves(swp(W,g))
        if fg!=gf: one+=1;two+=legal(z)
print('pairs on four different connections',tot,'| one order only (old rule)',one,'| of these, end web legal, so both orders open under rule (i):',two)
f=allsw(W);old=set(M0);nw=[(m,z) for m,z in f if m not in old and (m[2],m[3],m[0],m[1],m[5],m[4]) not in old];print('rule (i) alone: swaps',len(f),'new',len(nw),'bend change of new',Counter(nloops(z)-nloops(W) for _,z in nw),'%.0fs'%(time.time()-t0))
