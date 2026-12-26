# exact minimum number of layers, on the diamond network (periodic 4x4x4, 128 cells)
import itertools
L=4;D=[(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
A=[(x,y,z) for x in range(L) for y in range(L) for z in range(L)]
add=lambda a,d,s=1:tuple((a[i]+s*d[i])%L for i in range(3))
def nb(c,p): k,v=c; return ('B',add(v,D[p])) if k=='A' else ('A',add(v,D[p],-1))
def own(c): return [(c,p) for p in range(4)]
def both(c): return own(c)+[(nb(c,p),p) for p in range(4)]
cells=[('A',a) for a in A]+[('B',a) for a in A]
def mv(tok,mode):   # where one half can be after one layer (staying put is always allowed)
    c,p=tok;o=nb(c,p);r={tok}
    if mode=='R2': r|=set(both(c))|set(both(o))
    if mode=='N1': r|=set(own(c))|{(o,p)}
    if mode=='N2': # free own-cell moves before and after one crossing
        for q in range(4): r|=set(own(c))|set(own(nb(c,q)))
    return r
def lower(s,t,mode):
    f={s};n=0
    while t not in f: f=set().union(*[mv(x,mode) for x in f]);n+=1
    return n
def pairs():
    a1=('A',(0,0,0))
    for s in range(4):
        c=nb(a1,s)
        for u in range(4):
            if u==s: continue
            a2=nb(c,u)
            for p in range(4):
                for p2 in range(4):
                    if p!=s and p2!=u: yield a1,p,s,c,u,a2,p2
for m in('R2','N1','N2'):
    v=[lower((a1,p),(a2,p2),m) for a1,p,s,c,u,a2,p2 in pairs()]
    print(m,"lower bound on layers over all",len(v),"local swaps:",min(v),"to",max(v))
# explicit schedules, checked on the whole network: gates are lists of transpositions inside one cell's reach
def run(layers,mode,a1,p,a2,p2):
    st={(c,q):(c,q) for c in cells for q in range(4)}
    for gates in layers:
        used=set()
        for reach,swaps in gates:
            assert not used&set(reach);used|=set(reach)
            for x,y in swaps: assert x in reach and y in reach; st[x],st[y]=st[y],st[x]
    want={k:k for k in st};want[(a1,p)],want[(a2,p2)]=(a2,p2),(a1,p)
    return st==want
okR=okN=0;T=0
for a1,p,s,c,u,a2,p2 in pairs():
    T+=1
    e=[(both(a1),[((a1,p),(a1,s))]),(both(a2),[((a2,p2),(a2,u))])]
    okR+=run([e,[(both(c),[((a1,s),(a2,u))])],e],'R2',a1,p,a2,p2)
    e=[(own(a1),[((a1,p),(a1,s))]),(own(a2),[((a2,p2),(a2,u))])]
    x=[([(a1,s),(c,s)],[((a1,s),(c,s))]),([(a2,u),(c,u)],[((a2,u),(c,u))])]
    okN+=run([e,x,[(own(c),[((c,s),(c,u))])],x,e],'N1',a1,p,a2,p2)
print("three-layer schedule under R1-R3 exact on whole network:",okR,"of",T)
print("five-layer schedule under N1 exact:",okN,"of",T)
