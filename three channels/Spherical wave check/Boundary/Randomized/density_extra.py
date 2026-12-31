from density import *
import gzip
def audit():
    job=guard.limit()
    old=here0.parents[3]/'Graviton campaign 2026-12-10/chart_lifetime_evidence'
    a=[]
    plan=read(old/'L6H1_test_plan.json')
    for sw in (1000,2500,6000):
        guard.gate()
        p=old/f'L6H1_snapshot_{sw}.json.gz'
        with gzip.open(p) as f:
            b=b''
            while b'"nbr"' not in b[-150000:]:
                row=f.read(131072)
                if not row:break
                b+=row
                if len(b)>20000000:break
        d=json.loads(b.split(b', "nbr":')[0]+b'}')
        del b
        vt={int(k):int(v) for k,v in d['vtime'].items()}
        n0=len(vt);n4=len(d['pent']);n41=0
        for row in d['pent'].values():
            c=list(Counter(vt[k] for k in row).values())
            assert len(c)==2
            n41+=max(c)==4
        a.append(dict(sw=sw,n0=n0,n41=n41,n4=n4,v=n0/n41,other=(n4-n41)/n41,sha=sha(p)))
        del d
    print('older',a,guard.mem())
    r=[]
    for m in range(2):
        for j in range(2):
            rr=[read(here0/f'pair_{m}_{j}/{s}.json') for s in range(1,6)]
            z=rr[-1]['stats']
            r.append(dict(i=m,mode=j,n0=[x['current']['N0'] for x in rr],accepted=[z[8],z[11]],valid=z[7]+z[8],oldloss=rr[-1]['old_n0_lost']))
    early=[read(base/f'pilot/{i}/s15.json') for i in range(6)]
    print('accepted',r)
    prior=[dict(accepted=[x['stats'][8],x['stats'][11]],n0=x['info']['N0'],n41=x['info']['N41'],n32=x['info']['N32']) for x in early]
    print('prior',prior)
    p0=[]
    for i in range(2):
        for k in range(100000,200000,10000):
            q=read(folder/f'block_{k:08d}/verified.json')['items'][i]['state']
            v=np.array(q['V']);n=np.array(q['nv']);ix=(np.arange(-3,3)+np.argmax(v))%40
            hi=v>=.35*v.max()
            p0.append(dict(i=i,k=k,six=n[ix].sum()/v[ix].sum(),sixvol=int(v[ix].sum()),high=n[hi].sum()/v[hi].sum()))
    age=[]
    for i in range(2):
        q=read(here0/f'age{i}/1500.json')['info']
        age.append(dict(n0=q['N0'],n41=q['N41'],n32=q['N32'],v=q['N0']/q['N41'],other=q['N32']/q['N41']))
    put(here0/'density_extra.json',dict(older=a,host=plan['host'],prior=prior,short=r,age=age,central=p0))
if __name__=='__main__':audit()
