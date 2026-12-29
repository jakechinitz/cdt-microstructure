from directed_key import *
from pathlib import Path
import sys,math,json,csv
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Simplex without slices'))
from causal import check,split,seed
def direction(i,j):return 1 if (j//5-i//5)%3==1 else -1
def arrows(K,U,fixed):
    # Omitted signs recovered uniquely up to global reversal by connected time orientation.
    tag,d=check(K,U)
    if tag!='ok':return
    for h in (1,-1):
        if all(d.get(e,0)*h==s for e,s in fixed.items()):
            yield {(i,j) if s*h==1 else (j,i) for (i,j),s in d.items()}
def states():
    K,T=seed(3);d={(i,j):direction(i,j) for i,j in T}
    yield 'seed',K,next(arrows(K,T,d)),None
    for w,star in facets(K,4).items():
        e=tuple(sorted(set().union(*star)-set(w)))
        if e in facets(K,2):continue
        new={tuple(sorted((*e,*a))) for a in C(w,3)}
        J=K.difference(star)|new
        for U in [T,T|{e}]:
            if any(not split(s,U) for s in new):continue
            for A in arrows(J,U,d):yield '24',J,A,e
    for e,old in facets(K,2).items():
        if len(old)!=4:continue
        m=15;new={tuple(sorted((set(s)-{v})|{m})) for s in old for v in e}
        J=K.difference(old)|new
        spoke=sorted(set().union(*old));assert len(spoke)==6
        for flags in it.product((0,1),repeat=len(spoke)):
            U=(T-{e})|{(i,m) for i,b in zip(spoke,flags) if b}
            if any(not split(s,U) for s in new):continue
            for A in arrows(J,U,{a:b for a,b in d.items() if a!=e}):
                yield 'split',J,A,e
def make():
    buckets={};info=[];keyed=[]
    for kind,K,A,e in states():
        code,aut=key(K,A)
        if code not in buckets:
            buckets[code]=len(info)
            info.append(dict(id=len(info),kind=kind,aut=aut,N4=len(K),N0=len(set().union(*K)),simplices=sorted(K),arrows=sorted(A),sites=[]))
        t=info[buckets[code]];t['sites'].append(e)
        assert aut==t['aut']
    for t in info:
        t['ways']=len(t['sites'])
        t['reverse']=t['ways']*t['aut']/info[0]['aut']
        print(t['id'],t['kind'],t['aut'],t['ways'],t['reverse'],t['sites'][:1],flush=True)
        assert t['reverse'].is_integer()
    for t in info:
        t['W']=4**(t['N0']-15)/t['aut']
    for t in info:t['prob']=t['W']/sum(r['W'] for r in info)
    with open('directed.json','x') as f:json.dump(info,f)
    with open('exact.csv','x',newline='') as out:
        w=csv.DictWriter(out,fieldnames=['id','kind','N4','N0','aut','ways','reverse','prob'],extrasaction='ignore')
        w.writeheader();w.writerows(info)
if __name__=='__main__':make()
