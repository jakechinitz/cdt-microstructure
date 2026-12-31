import json,numpy as np
from collections import defaultdict
def summarize():
    out={}; rows=defaultdict(list)
    for a in ('16','32','archive'):
        for line in open('coverage_'+a+'.jsonl'):
            r=json.loads(line); rows[r['name']].append(r)
    assert len(rows)==10
    for n,v in rows.items():
        m=len(v)
        assert m==len(set(z['t'] for z in v))==(20 if n.startswith('H') else 15 if n in ('M64','R64') else 100)
        item={'m':m,'top_log':v[0]['all_log_top']}
        for k in ('1','3'):
            rec={a:float(np.mean([z[k][a] for z in v])) for a in ('union','incidence','selected','random')}
            u=np.array([z[k]['union'] for z in v])
            rec.update(halves=[x.mean() for x in np.array_split(u,2)],enrichment=rec['union']/rec['random'])
            item[k]=rec
        out[n]=item
        print(n, 'sum1/union1/sum3/union3/random3/selected3/halves3',np.round(100*np.array([item['1']['incidence'],item['1']['union'],item['3']['incidence'],item['3']['union'],item['3']['random'],item['3']['selected'],*item['3']['halves']]),2),'fold',round(item['3']['enrichment'],2))
    for k in ('1','3'):
        for f in ('incidence','union','random'):
            a=[out['H'+str(i)][k][f] for i in range(1,5)]
            print(k,f,np.round([np.mean(a[:2]),np.mean(a[2:]),sum(a[2:])/sum(a[:2])],5))
    with open('coverage_summary.json','x') as f:json.dump(out,f,indent=1)
if __name__=='__main__':summarize()
