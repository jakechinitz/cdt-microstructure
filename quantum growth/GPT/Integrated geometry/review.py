from pathlib import Path
import numpy as np
import csv, json
def read(name):
    with open(name) as f:
        return [{k:(v if k in ['mode','test'] else float(v) if v else 0.) for k,v in row.items()} for row in csv.DictReader(f)]
def sub(rows,**kw):
    return [r for r in rows if all(r[k]==v for k,v in kw.items())]
def mean(rows,k):return np.mean([row[k] for row in rows])
def report():
    a=read('states.csv');b=read('pair.csv');g=read('checked/geometry.csv')
    assert len(g)==72
    out={k:max(x[k] for x in a) for k in ['norm_err','energy_err','gradient_err','reverse_err','edge']}
    dev=[]
    for x in sub(a,cap=224):
        y,=sub(a,degree=6,cap=320,K=x['K'],r=x['r'],rough=x['rough'],t=x['t'])
        dev.append(abs(x['total']/y['total']-1))
    out['max_mean_change']=max(dev)
    out['product']={}
    for r in [.85,.99,1.]:
        for K in [24,48]:
            for rough in [0,1]:
                v=sub(a,degree=6,cap=320,r=r,K=K,rough=rough)
                out['product'][f'{r}/{K}/{rough}']=[v[-1]['total']/v[0]['total'],v[0]['spatial_cv'],v[-1]['spatial_cv']]
    out['pair']={}
    for r in [.85,.99]:
        full=sub(b,N=448,r=r)
        out['pair'][str(r)]={k:max(abs(x[k]) for x in full) for k in ['mean_error','sd_error']}
        out['pair'][str(r)]['last']=full[-1]
    out['geo']={}
    for K in [24,48]:
        for mode in ['refill','split']:
            base=sub(g,test='counts',K=K,mode=mode,time=1)
            for t in [2,4]:
                grow=sub(g,test='counts',K=K,mode=mode,time=t)
                def ratio(col):return mean(grow,col)/mean(base,col)
                target=ratio('tetra')**(1/3)
                z=dict(target=target,tetra=ratio('tetra'),hops=ratio('hops'),diffusion=ratio('diffusion'),
                    anis=mean(grow,'anisotropy'),hub0=mean(base,'hub'),hub=mean(grow,'hub'),
                    maxanis=max(r['anisotropy'] for r in grow))
                z['passed']=bool(max(abs(z[f]/target-1) for f in ['hops','diffusion'])<=.1 and z['anis']<1.2 and z['hub']<=z['hub0'])
                out['geo'][f'{K}/{mode}/{t}']=z
    out['diag']={}
    for r in [.85,.99,1.]:
        for mode in ['refill','split']:
            ga=sub(g,test='diagnostic',r=r,mode=mode);init=sub(ga,time=0);fin=sub(ga,time=max(x['time'] for x in ga))
            out['diag'][f'{r}/{mode}']={k:mean(fin,k)/mean(init,k) for k in ['vertices','tetra','hops','diffusion','hub']}
    return out
if __name__=='__main__':
    out=report()
    print(json.dumps(out,indent=1))
    with open('diagnostics.json','x') as f:json.dump(out,f,indent=2)
