from pathlib import Path
import json,os,sys,hashlib,gzip,psutil,numpy as np,re,itertools
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
base=Path('C:/cdt_phase_test/large_volume_2026-12-08/runs')
def geom(f,ref=None):
 raw=gzip.open(f,'rb').read() if f.suffix=='.gz' else f.read_bytes()
 h=hashlib.sha256(raw).hexdigest()
 i=raw.index(b'"pent"'); j=raw.index(b'"nbr"')
 v=json.loads(raw[:i].rstrip(b', ')+b'}')['vtime']
 ids=np.array(list(v),dtype=np.int64);ticks=np.array(list(v.values()),int)
 z=np.argsort(ids);ids=ids[z];ticks=ticks[z]
 nums=re.sub(rb'"\d+": *\[',b'',raw[raw.index(b'{',i)+1:raw.index(b'}',i,j)]).replace(b']',b'')
 a=np.fromstring(nums,dtype=np.int64,sep=',').reshape(-1,5)
 a.sort(axis=1)
 loc=np.searchsorted(ids,a)
 assert np.array_equal(ids[loc],a)
 counts=np.bincount(loc.ravel())
 peak=np.zeros(80,int);np.maximum.at(peak,ticks,counts)
 if ref:
    assert ref['N4']==len(a) and ref['N0']==len(ids) and ref['O']==peak.tolist()
    assert ref['nv']==np.bincount(ticks).tolist()
 return dict(f=f.name,sha=h,ids=ids,ticks=ticks,c=counts,A=a,O=peak,rank=ids[np.argsort(-counts,kind='stable')])
def loss(initial,final):
 u=initial['rank'][:30];w=final['rank'][:30]
 def sets(g):
    a=g['A']
    mask=np.isin(a,u,kind='sort')
    ii,jj=np.where(mask)
    hub=a[ii,jj]
    around=a[ii]
    bonds={int(i):set() for i in u}
    for i in u:
        row=around[hub==i]
        bonds[int(i)]=set(np.unique(row).tolist())-{int(i)}
    return bonds, set(map(bytes,a[mask.any(axis=1)]))
 f,g=sets(initial);b,k=sets(final)
 def val(d):return {int(i):int(v) for i,v in zip(d['ids'],d['c'])}
 c0=val(initial);c1=val(final)
 return dict(all_ids=len(c0.keys() & c1.keys())/len(c0),alive=sum(int(i in c1) for i in u),still_top=len(set(u)&set(w)),
    order_ratio=sum(c1.get(i,0) for i in u)/sum(c0[i] for i in u),
    neighbor_retained=sum(len(f[i]&b[i]) for i in u)/sum(map(len,f.values())),
    old_share_of_final=sum(len(f[i]&b[i]) for i in u)/sum(map(len,b.values())),
    simplices_retained=len(g&k)/len(g),n_common=len(g&k),n_old=len(g))
def main():
 data={};cores={}
 for p in sorted(base.glob('H[1-4]')):
    s=int((p/'start_sweep.txt').read_text())
    ref={x['sweep']-s:x for x in map(json.loads,open(p/'op2_log.jsonl'))}
    src=p/read(p/'cfg.json')['input']
    rr={0:geom(src)}
    for n in [10000,390000,590000]:
        rr[n]=geom(p/'snapshots'/f'state_{s+n}.json.gz',ref[n])
    records={}
    for t,g in rr.items():
        v=g['rank'][:30]
        ix=np.searchsorted(g['ids'],v)
        records[t]=dict(file=g['f'],hash=g['sha'],O=g['O'].tolist(),nv=np.bincount(g['ticks']).tolist(),n=len(g['ids']),top30=v.tolist(),top_order=g['c'][ix].tolist(),top_layers=g['ticks'][ix].tolist())
    links={f'{x}-{y}':loss(rr[x],rr[y]) for x,y in [(0,10000),(0,590000),(10000,590000),(390000,590000)]}
    data[p.name]=dict(points=records,links=links)
    cores[p.name]={}
    for t in (0,590000):
       g=rr[t]; zz=set(g['ids'].tolist());e=set()
       # Record shared incidence in the old high-degree core with multiple matches.
       for v in g['rank'][:30]:
          a=g['A']; e.update((int(v),w) for w in np.unique(a[(a==v).any(1)]).tolist() if w!=v)
       cores[p.name][t]=(zz,set(g['rank'][:30].tolist()),e)
    print(p.name,links['10000-590000'],flush=True)
    del rr
 cross={}
 for i,j in itertools.combinations(cores,2):
    cross[i+j]={}
    for t in (0,590000):
        a,b,e=cores[i][t];x,y,r=cores[j][t]
        cross[i+j][t]=dict(common_ids=len(a&x),top30=len(b&y),hub_arcs=len(e&r))
 common={t:sorted(set.intersection(*(c[t][1] for c in cores.values()))) for t in [0,590000]}
 print('common hub IDs',common,flush=True)
 with open('memory.json','x') as f:json.dump(dict(runs=data,overlap=cross,common=common),f,indent=1)
def read(p):return json.loads(p.read_bytes())
if __name__=='__main__':main()
