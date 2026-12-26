"""Recover intrinsic information on copies and long-edge neighborhoods, using the unchanged geometry."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from pairs import *
from datetime import datetime
o=(0,0,0,8)
def signatures(w):
    t=w.ticks()
    incident=defaultdict(Counter);links=defaultdict(set)
    for f,p in w.P:
        if t[f[-1]]-t[f[0]]<6:continue
        for i,j in combinations(range(5),2):
            a,b=f[i],f[j]
            if t[b]-t[a]!=6:continue
            h=tuple(t[x]-t[a] for x in f)
            incident[a,b][h]+=1
            links[a,b].update(set(f)-{a,b})
    groups=Counter()
    for e,pat in incident.items():
        key=(tuple(sorted(pat.items())),tuple(sorted(t[u]-t[e[0]] for u in links[e])))
        groups[key]+=1
    result=[]
    for (pat,link),n in groups.most_common():
        result.append(dict(n=n,pat=pat,link=link,maxspan=max(h[-1]-h[0] for h,c in pat)))
    print('6-edges',len(incident),'neighborhoods',len(groups),'isolated',Counter(g['maxspan'] for g in result))
    return result
def start(w):
    t=w.ticks();inn=Counter(w.arrows.values());v=w.ids[o,zero]
    rows=[]
    for j in range(10):
        rows.append([t[v],inn[v],[(t[w.arrows[v,i]],inn[w.arrows[v,i]]) for i in I]])
        v=w.arrows[v,0]
    return rows
if __name__=='__main__':
    out=here/datetime.now().strftime('data_%Y%m%d_%H%M%S');out.mkdir()
    print(out,flush=True)
    for name,B in [('one',[o]),('two',[o,o]),('near',[o,(1,3,0,8)]),('overlap',[o,(2,1,3,11)]),('far',[o,(2,2,2,8)])]:
        w=History(4,36,B);print(name,start(w)[:4],flush=True)
        rec=dict(sites=B,sequence=start(w),stars=signatures(w))
        with (out/(name+'.json')).open('x') as f:json.dump(rec,f)
        del w;gc.collect()
