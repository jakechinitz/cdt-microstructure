import csv,sys,subprocess,re,math
from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations as C
from functools import lru_cache
OLD=Path('../Block size screen');CL=Path('../../Free webs 2026-12-26/Whole universe/One or many')
def save(fn,a):
    with open(fn,'x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=a[0]);w.writeheader();w.writerows(a)
@lru_cache(None)
def relvol(tags,a):
    from fractions import Fraction as F
    t=sum(tags);ar={8:.8,10:1.,12:1.2}[a]
    if t==4:
        deg=Counter(x for e,b in zip(C(range(5),2),tags) if b for x in e)
        t=5 if max(deg.values())==2 else 4
    d={1:ar*(8-3*ar),2:-4*ar**2+12*ar-3,3:-3*ar**2+12*ar-4,4:8*ar-3,5:-(2*ar-7)*(2*ar-1),6:12*ar-7}
    return math.sqrt(d[t]/5)
def mesh(path):
    K=[];W=defaultdict(list);L={};sp=defaultdict(set)
    for raw in path.read_text().splitlines():
        a=list(map(int,raw.split()));assert len(a)==15;p=a[:5];q=tuple(sorted(p))
        for w in C(q,4):W[w].append(len(K))
        for (x,y),s in zip(C(p,2),a[5:]):
            if x>y:x,y,s=y,x,-s
            assert L.setdefault((x,y),s)==s
            if not s:sp[x].add(y);sp[y].add(x)
        K.append(q)
    assert len(set(K))==len(K) and all(len(v)==2 for v in W.values())
    return K,W,L,sp
def find(K,W,L,sp):
    # Every wall abcde minus one point occurs in a pair of four-simplices.
    # For a spatial triangle abc look up tetrahedral completions d,e via its link.
    by=defaultdict(set)
    for w in W:
        if any(L[e] for e in C(w,2)):continue
        for i,u in enumerate(w):by[w[:i]+w[i+1:]].add(u)
    F=set()
    for tri,ext in by.items():
        for x,y in C(sorted(v for v in ext if v>tri[-1]),2):
            if y in sp[x] and all(w in W for w in C(tri+(x,y),4)):F.add(tri+(x,y))
    assert not F.intersection(K)
    return F
def measure(path,a=10,group='old'):
    K,W,L,sp=mesh(path)
    F=find(K,W,L,sp);h=Counter(w for f in F for w in C(f,4))
    G=[[] for _ in K]
    for w,(x,y) in W.items():
        if w not in h:G[x].append(y);G[y].append(x)
    parts=[];seen=set()
    for i in range(len(K)):
        if i in seen:continue
        q=[i];seen.add(i)
        for x in q:
            for y in G[x]:
                if y not in seen:q.append(y);seen.add(y)
        parts.append(q)
    vv=[relvol(tuple(bool(L[e]) for e in C(p,2)),a) for p in K]
    volumes=sorted([sum(vv[i] for i in q) for q in parts],reverse=True)
    sizes=sorted(map(len,parts),reverse=True)
    return dict(group=group,web=path.stem,alpha=a/10,N4=len(K),N0=len(set(x for p in K for x in p)),necks=len(F),shared_walls=sum(v>1 for v in h.values()),parts=len(parts),max_size=sizes[0],share=sizes[0]/len(K),volume=sum(vv),vol_share=volumes[0]/sum(vv),sizes=' '.join(map(str,sizes)))
def claude(files,rows,output):
    lines=subprocess.check_output([sys.executable,'-B',str(CL/'seg.py'),*map(str,files)],text=True)
    with open(output,'x') as f:f.write(lines)
    assert len(rows)==len(lines.splitlines())
    for line,r in zip(lines.splitlines(),rows):
        q=re.search(r'pieces\s+(\d+) necks\s+(\d+) parts\s+(\d+).*largest part: (\d+) pieces',line)
        assert list(map(int,q.groups()))==[r[k] for k in ['N4','necks','parts','max_size']],line
if __name__=='__main__':
    files=[];rows=[]
    for glob,group,folder in [('web_*.txt','Claude',CL),('u512_*_16000_*.wind','rotation',Path('../Concentration')),('*.wind','screen',OLD)]:
        for w in sorted(folder.glob(glob)):
            stem=w.stem
            if group!='Claude' and (stem.endswith('_0') or stem.startswith(('smoke','control'))):continue
            p=w.with_suffix('.txt');files.append(p)
            a=(8,10,12)[int(stem[6])] if stem.startswith('length') else 10
            rows.append(measure(p,a,group))
    claude(files,rows,'seg_saved.txt');save('saved.csv',rows)
    print('Matched',len(rows))
    for r in rows:
        if r['group']!='rotation':print(r['web'],r['necks'],r['parts'],round(100*r['share'],1),flush=True)
