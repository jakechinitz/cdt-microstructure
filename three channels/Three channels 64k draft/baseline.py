"""Read the original 32k parents. No sampling and no changes to any scoring script."""
from pathlib import Path
import sys,json,itertools,statistics
root = Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'Three channels opposite 32k'))
import analysis32 as a
from opposite import sha,read,data,source,check,verify

def runs(mask):
    return [dict(start=i+1,end=j+1,blocks=j-i+1,left_edge=i==0,right_edge=j==9)
        for i,j in ((g[0],g[-1]) for g in (list(k) for flag,k in
        itertools.groupby(range(len(mask)),lambda k:mask[k]) if flag))]

def summarize(blocks):
    check(len(blocks)==10,'need ten blocks')
    labels=[b['level'] for b in blocks]
    high=[x=='high' for x in labels]
    possible=[x in ('high','unresolved') for x in labels]
    def longest(mask):
        return max([r['blocks'] for r in runs(mask)] or [0])
    vals=[x['L'] for x in blocks if 'L' in x]
    return dict(high_bounds=[sum(high),sum(possible)],longest_bounds=[longest(high),longest(possible)],
        median_L=statistics.median(vals) if len(vals)==10 else None,maximum_available_L=max(vals,default=None),
        high_episodes=runs(high),sustained_visits=a.visits(blocks))

def main():
    verify()
    meta=read(data/'complete.json')
    checkpoint=data/'block_00200000'
    check(sha(checkpoint/'verified.json')==meta['endhash']=='2c70bc4524c78d2fa4740b2a5fdc1d0406d6bf405bd75d5aa4e5e7887b9b1b43','manifest')
    check(meta['end']==200000 and meta['profiles']==sha(data/'profiles.jsonl'),'profile')
    state=read(checkpoint/'verified.json')
    design=read(source/'design.json')
    check(state['signature']==design['signature'] and len(set(state['streams']))==2,'engine or streams')
    official=read(source/'score_20261231_014014_954857/results.json')
    check(official['locked']==sha(source/'design.json'),'score design')
    rows=[[],[]]
    with open(data/'profiles.jsonl','rb') as f:
        for j,line in enumerate(f,1):
            if j%50:continue
            r=json.loads(line)
            check(r['sweeps']==j*4 and len(r['slots'])==2,'timing')
            for i,s in enumerate(r['slots']):
                check(s['id']==i,'order')
                rows[i].append(dict(since=j*4,**s))
    check(j==50000 and r['slots']==[x['state'] for x in state['items']],'endpoints')
    final={}
    for i,w in enumerate(rows):
        item=state['items'][i]
        check(sha(checkpoint/item['file'])==item['sha256'],'parent hash')
        key='web'+str(i+1)
        old=official['branches'][key]['shape']
        check(a.block(w,100000,200000)['L']==old['stutter']['L'],'original L')
        blocks=[a.block(w,t,t+20000) for t in range(0,200000,20000)]
        final[key]=dict(origin=design['origins'][i]['seed'],sha256=item['sha256'],
            final_L=old['stutter']['L'],coverage=old['clear']['0.05'],peaks=old['peaks'],
            summary=summarize(blocks),blocks=blocks)
    print(json.dumps(final,indent=2,allow_nan=False))

if __name__=='__main__':main()
