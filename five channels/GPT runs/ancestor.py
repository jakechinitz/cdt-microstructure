"""Which of the original high-incidence relationships still exist at matched endpoints?"""
import sys
sys.dont_write_bytecode=True
from turnover import *
root=H.parent/'inputs'/'A5c_sweep500000.json'
h=17452146
def geometry(p):
    v,t,j=load(p)
    o=np.bincount(j.ravel())
    i=v.searchsorted(h)
    assert v[i]==h and t[i]==64
    star=j[(j==i).any(axis=1)]
    others=v[star[star!=i]]
    contacts=Counter(map(int,others))
    cells={tuple(row) for row in np.sort(v[star],axis=1).tolist()}
    top=list(map(int,v[o.argsort()[::-1][:10]]))
    return dict(ids=set(map(int,v)),contacts=contacts,cells=cells,top=top,rank=1+int((o>o[i]).sum()),order=int(o[i]))
def sums(A,G):
    e=A['contacts']
    return dict(rank=G['rank'],order=G['order'],oldv=len(A['ids']&G['ids']),n=len(G['ids']),neighbours=len(G['contacts']),old_contacts=len(e.keys()&G['contacts'].keys()),old_top10_surviving=len(set(A['top'])&G['ids']),top10_from_ancestor=len(A['ids']&set(G['top'])),top10_overlap=len(set(A['top'])&set(G['top'])),shared_pieces=len(A['cells']&G['cells']))
a=geometry(root)
nms=['C15','C15B','C40','C40B']
result={}
for n in ('C15','C40','C21'):
    c=json.loads((H/n/'cfg.json').read_bytes())
    assert (H/n/c['input']).resolve()==root.resolve()
    x=geometry(H/n/'state.json')
    print(n,'control',sums(a,x),flush=True)
    result[n+'_control']=sums(a,x)
sides={n:geometry(path(n,150000)) for n in nms}
for n,x in sides.items():
    result[n]=sums(a,x)
    print(n,result[n])
result['root']=sums(a,a)
print('ancestor',result['root'])
for n,m in combinations(nms,2):
    x,y=sides[n],sides[m]
    seed=geometry(path(n,0)) if n.rstrip('B')==m.rstrip('B') else a
    common=x['contacts'].keys()&y['contacts'].keys()&seed['ids']
    print(n,m,'shared inherited neighbours',len(common),'already linked to central vertex at split',len(common&seed['contacts'].keys()))
common=set.intersection(a['ids'],*(g['ids'] for g in sides.values()))
near=set.intersection(set(a['contacts']),*(set(g['contacts']) for g in sides.values()))
print('ancestor ids in all',len(common),'shared direct contacts',len(near))
result['all_shared']=dict(common=sorted(common),near=sorted(near))
with (base/'ancestry.json').open('x') as f:json.dump(result,f,indent=1)
