from late import *
import csv,io
def read(p):return json.loads((here0/p).read_bytes())
def table():
    assert read('pretrial.json')==read('completed.json')
    for f in ('pretrial.json','beforelate.json'):
        assert all(sha(here0/k)==v for k,v in read(f).items())
    results=[]
    for i in range(2):
        for j in range(2):
            sub=f'pair_{i}_{j}/'
            r=[read(sub+str(k)+'.json') for k in range(1,6)]
            v=np.array([x['vol'] for x in r])[:,:,0]
            d=r[-1]
            assert keys(get(i,j,5))[0]==keys(get(i,j,0))[0]
            assert rep(get(i,0,0))==rep(get(i,1,0))
            a=count=[]
            flips=sum(x['spatial'] for x in r)
            y=dict(branch=i,arm=j,cpu=d['cpu'],sec=d['elapsed'],vol=v[-1].mean(),meanvol=v.mean(),
               lost=sum(d['gone']),eps=sum(d['gone'])/d['cpu'],tet_lost=1-np.mean(d['kept'][1:]),diag_lost=d['diag_gone'],
               flips=flips,last100=d['spatial'],timelike=sum(x['temporal'] for x in r),v_lost=d['old_n0_lost'])
            results.append(y); print(y)
    z=[]
    for i in range(2):
        for rate in (0,1,8):
            sub=f'late_{i}_{rate}/';d=read(sub+'4.json')
            with np.load(here0/sub/'end.npz') as q:state=tuple(q[k] for k in 'hvp')
            x=api.Geometry(state);x.audit();assert x.info()==d['info'];del x
            assert keys(state)[0]==keys(get(i))[0]
            y=dict(branch=i,rate=rate,cpu=d['cpu'],sec=d['elapsed'],vol=np.mean(d['vol'][-100:]),lost=d['gone'],eps=d['gone']/d['cpu'],
            grid_gone=d['grid_gone'],grid_tets_gone=1-np.mean(d['original'][1:]),old_vertex_lost=d['old_vertex_lost'],
            spatial=d['spatial'],time=d['temporal'],touched=d['touched'],new=d['newly_touched'],new_loss=d['new_loss'],free_turnover=1-np.mean(d['remaining'][1:]))
            z.append(y);print(y)
    for dataset,tag in [(results,'first'),(z,'late')]:
        s=io.StringIO();w=csv.DictWriter(s,fieldnames=list(dataset[0]),lineterminator='\n')
        w.writeheader();w.writerows(dataset)
        p=here0/(tag+'_results.csv')
        if p.exists():assert p.read_bytes()==s.getvalue().encode()
        else:
            with p.open('xb') as f:f.write(s.getvalue().encode())
    print('first speed',[results[j+1]['eps']/results[j]['eps'] for j in (0,2)])
    print('late speed',[(z[j+1]['eps']/z[j]['eps'],z[j+2]['eps']/z[j]['eps'],z[j+2]['eps']/z[j+1]['eps']) for j in (0,3)])
if __name__=='__main__':
    job=guard.limit()
    table()
