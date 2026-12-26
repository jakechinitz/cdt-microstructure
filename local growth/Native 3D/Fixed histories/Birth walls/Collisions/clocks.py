"""Check fixed-piece clocks on directed histories. Do not write to the inputs."""
import sys,collections,json
from pathlib import Path
root=Path(__file__).resolve().parent
src=root.parents[4]/'Birth pieces 2026-12-25'
if not src.exists():src=root/'inputs'
sys.path.insert(0,str(src))
from closed import Web
from collections import Counter,defaultdict,deque
def solve(P,early):
    edges=defaultdict(dict)
    for f,_ in P:
        for a,b in zip(f,f[1:]):edges[a][b]=1
        edges[f[-1]][f[0]]=-5
    d=early.copy()
    pending=set(d);queue=deque(sorted(d,key=d.get))
    prev={};depth=Counter()
    while queue:
        a=queue.popleft();pending.remove(a)
        for b,c in edges[a].items():
            if d[b]<d[a]+c:
                d[b]=d[a]+c
                prev[b]=a;depth[b]=depth[a]+1
                if depth[b]>8 and (depth[b]%8==1 or depth[b]>=len(d)):
                    seen={};cur=b;path=[]
                    while cur in prev and cur not in seen:
                        seen[cur]=len(path);path.append(cur);cur=prev[cur]
                    if cur in seen:
                        cycle=path[seen[cur]:][::-1]
                        weights=[edges[i][j] for i,j in zip(cycle,cycle[1:]+cycle[:1])]
                        assert sum(weights)>0
                        return None,dict(cycle=cycle,weights=weights)
                if b not in pending:
                    queue.append(b);pending.add(b)
    return d,{}
def report(w,lo,hi):
    P=w.P;t=w.ticks()
    d,fail=solve(P,t)
    all_edges={e for f,_ in P for e in zip(f,f[1:])}
    out=defaultdict(set)
    for x,y in all_edges:out[x].add(y)
    reduced=Counter()
    for x in t:
        if not lo<=t[x]<=hi:continue
        children=out[x];seen=set(children)
        todo=list(children);end=max(t[z] for z in children)
        indirect=set()
        while todo:
            a=todo.pop()
            if t[a]>=end:continue
            for b in out[a]:
                if b in children:indirect.add(b)
                if b not in seen:seen.add(b);todo.append(b)
        reduced[len(children-indirect)]+=1
    r=dict(pieces=len(P),unread=len(w.lost),peak_out=max(map(len,out.values())),reduced=dict(reduced),worst_span=max(t[f[-1]]-t[f[0]] for f,_ in P),**fail)
    if d is not None:
        assert all(4<=d[f[-1]]-d[f[0]]<=5 and all(d[x]<d[y] for x,y in zip(f,f[1:])) for f,_ in P)
        bad=null=internal=0
        faces=defaultdict(list)
        for f,_ in P:
            for i in range(5):faces[f[:i]+f[i+1:]].append(f[i])
        for f,opp in faces.items():
            if len(opp)!=2:
                if lo<=t[f[0]] and t[f[-1]]<=hi:internal+=1
                continue
            if d[f[-1]]-d[f[0]]==3:
                null+=1
                a,b=sorted(map(d.get,opp))
                bad+=int(not a<d[f[0]]<d[f[-1]]<b)
        r.update(retimed=sum(d[v]>t[v] for v in d),max_delay=max(d[v]-t[v] for v in d),first=min((t[v] for v in d if d[v]>t[v]),default=None),folds=bad,null=null,unpaired=internal,final=Counter(d.values())[hi])
    return r
def run(n,T,spots,axes=range(4),cls=Web):
    w=cls(n,T)
    for spot in spots:
        for k in axes:w.birth(w.ids[spot],k)
    return report(w,5,T-6)
if __name__=='__main__':
    spot=(0,0,0,8)
    for steps in (1,2,3,4):
        print(steps,json.dumps(run(4,26,[spot],range(steps))),flush=True)
