from landing import *
from copy import deepcopy
def combined():
    f={}
    for p in sorted(folder.glob('run_*.jsonl')):
        for z in map(json.loads,p.read_text().splitlines()):
            if 'bounded' in z['rules']:f[z['label']]=z
    return f
def tableset(mode):
    R=deepcopy(load());f=combined()
    for a in R:
        q=f[a['label']]
        assert q['unit_conflicts']==0
        if mode=='near':
            r=json.loads(sorted(folder.glob('near_'+a['label']+'_*.json'))[-1].read_text())
            assert r['kkt']<.001
        else:r=q['rules'][mode]
        assert not any(r['bad']) and q['L']==a['L']
        assert min(r['extent'])>4 and max(r['extent'])<a['L']-2
        if mode.startswith('bounded'):assert not r['negative']
        a['rules']=[r,r]
    slices(R,0)
    return R
def compare(out,modes,days):
    out.mkdir();logs=[];P={}
    for mode in modes:
        R=tableset(mode)
        for D in days:
            T=info(R,0,D,125,.001)
            X=T[0]
            for policy,method in product(['both','distinct'],['count','action']):
                r,prob=measure(T,0,D,125,.001,policy,method)
                r['rule']=mode
                if prob is not None:
                    idx,p=prob
                    r['repeat_steps']=float(p@X[idx,5])
                    if D==408 and policy=='both':
                        key=mode+'_'+method
                        m,s,x=sample(X,prob,slices(R,0),D,497+len(logs),N=2048)
                        P[key]=np.array([m,s]);r.update(x)
                    if policy=='both':print(mode,D,method,*(round(r[k],5) for k in ['episodes','any_repeat','one_excursion','mean_V4']),flush=True)
                logs.append(r)
            del T,X;gc.collect()
    csvout(out/'counts.csv',logs)
    np.savez_compressed(out/'profiles.npz',**P)
if __name__=='__main__':
    compare(folder/datetime.now().strftime('history_%Y%m%d_%H%M%S'),['claude','bounded','boundedMin'],[136,204,272,340,408])
