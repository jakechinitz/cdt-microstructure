"""Audit simultaneous endpoints using homology obstructions independently of the arc test.
Keep masks for the order and clock checks. Each bit is one of the 12 original swaps.
"""
from event_cube import *
from geometry import DS,eliminate,F
from pathlib import Path
import json
def dual(W):
    V,E,G,port=quotient(W)
    tree=DS();gens=set()
    for k,(a,r,b,t,f) in enumerate(W,1):
        if not tree.join(a,b):gens.add(k)
    assert len(gens)>=21
    seen=set();words=[];rims=defaultdict(set)
    for a in G:
        if a in seen:continue
        x=a;k=0;word=[]
        while x not in seen:
            seen.add(x)
            k,x=next((j,y) for j,y in G[x] if j!=-k)
            rims[abs(k)-1].add(len(words))
            if abs(k) in gens:word.append(k)
        assert x==a
        words.append(word)
    return V,gens,words,rims
def homology(gens,words):
    pivot={}
    for w in words:
        a=0
        for j in w:a^=1<<abs(j)
        while a:
            k=a.bit_length()
            if k not in pivot:pivot[k]=a;break
            a^=pivot[k]
    return len(gens)-len(pivot)
def scan2():
    D,L=start();S=asweb(D[1]);ms=L[1]
    updates=[{k:asweb(m.after)[k] for k in m.c} for m in ms]
    res={};out={};failed=[]
    for mask in range(1<<len(ms)):
        Y=dict(S)
        for j,a in enumerate(updates):
            if mask>>j&1:Y.update(a)
        W=web(Y)
        V,gens,words,rims=dual(W)
        h=homology(gens,words);n=len(words)
        assert all(len({Y[c,r][0] for r in range(4)})==4 for c in range(10))
        assert all(len({V((k,j)) for j in range(10)})==10 for k in range(20))
        assert len({V((k,j)) for k in range(20) for j in range(10)})==n-20
        if len(gens)>21:res[mask]=(-len(gens)+20,n,0);continue
        if h:res[mask]=(h,n,0);continue
        g,r=eliminate(gens,words)
        if g:
            failed.append((mask,g,r));res[mask]=(-1,n,0);continue
        pts={k:{V((k[0],x)) for x in F[k[1]]} for k in Y}
        ed=dict(zip(Y,[rims[k] for k in range(40)]));good=0
        assert all(len(e)==6 for e in ed.values())
        for i,u in enumerate(ms):
            a,b=u.c
            v=len(pts[a]&pts[b]);e=len(ed[a]&ed[b])
            if 0<e<6 and v==e+1:good|=1<<i
        res[mask]=(h,n,good);out[mask]=(n,good)
    print('homology dimension over F2 (-1 unresolved, -c disconnected c components)',Counter(v[0] for v in res.values()),'unresolved',failed[:1])
    print('triples',Counter(x[0] for m,x in res.items() if m.bit_count()==3))
    print('masks',[(i,res[i]) for i in (0,1,2,512,3,513,514,515,4095)])
    if not Path('event_masks_v2.json').exists():
        with open('event_masks_v2.json','x') as file:json.dump(res,file)
    check(ms,out)
    return ms,res
if __name__=='__main__':
    from geometry import F
    scan2()
