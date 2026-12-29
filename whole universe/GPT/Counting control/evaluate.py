import csv,sys,struct,math
from pathlib import Path
from itertools import combinations as C
from collections import Counter, defaultdict
sys.path[:0]=['../Fragmentation','../Block size screen']
from segment import save,claude
from analyze import verify
def components(W,F,n):
    cuts={t for f in F for t in C(f,4)}
    root=list(range(n))
    def get(i):
        while i!=root[i]:
            root[i]=root[root[i]]
            i=root[i]
        return i
    for t,(a,b) in W.items():
        if t not in cuts:root[get(a)]=get(b)
    sizes=sorted(Counter(get(i) for i in range(n)).values(),reverse=True)
    return len(sizes),sizes[0]
def measure(data):
    W=defaultdict(list);K=set();T=set()
    for i,a in enumerate(data):
        p=a[:5];q=tuple(sorted(p));K.add(q)
        for t in C(q,4):W[t].append(i)
        for e,s in zip(C(p,2),a[5:]):
            if s:T.add(tuple(sorted(e)))
    assert len(K)==len(data)
    ext=defaultdict(list)
    for w in W:ext[w[:3]].append(w[3])
    F=set()
    for t,v in ext.items():
        for a,b in C(sorted(v),2):
            f=t+(a,b)
            if f not in K and all(h in W for h in C(f,4)):F.add(f)
    A=[f for f in F if T.isdisjoint(C(f,2))]
    n=len(K);parts,m=components(W,A,n)
    anyparts,k=components(W,F,n) if len(F)!=len(A) else (parts,m)
    assert k<=m
    return dict(necks=len(A),parts=parts,max_size=m,largest=m/n,shells=len(F),anyparts=anyparts,anylargest=k/n)
def read(name):
    h=list(csv.DictReader(open(name+'.csv')))
    assert int(h[-1]['sweep'])==6000
    a=name.endswith('_on');eps=.0005 if name.startswith('r0_') else .02
    geo=list(csv.reader(open(name+'.geom')))
    assert len(h)==len(geo)==601
    err=0.
    for r,g in zip(h,geo):
        n=int(r['N4']);v=int(r['N0'])
        logw=(math.log(4.)*v if a else 0)-.8*n-eps*(n-1024)**2
        err=max(err,abs(logw-float(g[2])))
        assert int(g[0])==int(r['sweep']) and sum(map(int,g[-3:]))==2*(n+v)
    assert err<1e-6
    if a and eps==.0005:
        src='../Fragmentation/a1_'+name.split('_')[1]+'.csv'
        prev=list(csv.DictReader(open(src)))
        assert prev==h[:len(prev)]
    rows=[]
    with open(name+'.bin','rb') as f:
        for i in range(20,6001,20):
            sw,n=struct.unpack('<ii',f.read(8))
            r=h[i//10];assert sw==i and int(r['N4'])==n
            data=list(struct.iter_unpack('<15h',f.read(30*n)))
            stats=measure(data)
            rows.append(dict(run=name,**{k:int(v) if k in ('sweep','N4','N0') else v for k,v in r.items()},**stats))
        assert not f.read(1)
    p=Path(name+'_6000.txt')
    assert [tuple(map(int,l.split())) for l in p.read_text().splitlines()]==data
    check=verify(p.stem)
    print(name,'endpoint',n,r['N0'],stats['necks'],round(stats['largest'],3),'late mean',round(sum(t['largest'] for t in rows[150:])/150,3),flush=True)
    return rows,dict(**check,err=err)
def evaluate(i):
    rows=[];checks=[];paths=[]
    for start in ['thin','spread']:
        for arm in ['off','on']:
            name=f'r{i}_{start}_{arm}'
            r,c=read(name);rows+=r;checks.append(c);paths.append(Path(name+'_6000.txt'))
    claude(paths,rows[299::300],f'compare{i}.txt')
    save(f'checks{i}.csv',checks);save(f'data{i}.csv',rows)
if __name__=='__main__':
    for a in sys.argv[1:]:evaluate(int(a))
