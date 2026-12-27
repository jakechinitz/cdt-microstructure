import json
from pathlib import Path
from review import read,sub
def maxerr(rows,key):
    return max(abs(row[key]) for row in rows)
def assess():
    tests=json.loads(Path('diagnostics.json').read_text())
    lengths=json.loads(Path('lengths.json').read_text())
    oracle=read('rank.csv')
    repeat=read('restart.csv')
    assert len(oracle)==175 and len(repeat)==88
    ans={}
    ans['numerics']=max(tests[k] for k in ['norm_err','energy_err','reverse_err','gradient_err'])<1e-6 and tests['max_mean_change']<.01
    ans['product_mean']=all(q['mean_error']<.05 for q in tests['pair'].values())
    ans['product_sd']=all(q['sd_error']<.1 for q in tests['pair'].values())
    for mode in ['refill','split']:
        ans[mode]=all(tests['geo'][f'48/{mode}/{m}']['passed'] for m in [2,4])
    ans['production_ready']=False
    ans['issues']=['No calibrated clock or vacuum identification','Geometry is a completion of counts with no metric feedback','No correlated 27-region validated propagation']
    ans['snapshot']={}
    for k in [1,2,4,8,16,32,64]:
        o=sub(oracle,rank=k)
        mass=min(x['mass'] for x in o)
        em=maxerr(o,'mean_err');es=maxerr(o,'sd_err')
        ans['snapshot'][k]=dict(min_mass=mass,max_mean_err=em,max_sd_err=es,passed=mass>=.999 and em<.01 and es<.05)
    ans['restart']={}
    for k in [8,32]:
        ans['restart'][k]={}
        for r in [.99,.85,1.]:
            rows=sub(repeat,r=r,rank=k,reverse=0)
            back=sub(repeat,r=r,rank=k,reverse=1)
            em=maxerr(rows,'meanerr');es=maxerr(rows,'sderr')
            inf=rows[-1]['infidelity']
            ans['restart'][k][r]=dict(max_mean_err=em,max_sd_err=es,final_infidelity=inf,
                peak_energy_drift=maxerr(rows,'energy_drift'),back_infidelity=back[-1]['infidelity'],
                passed=em<.01 and es<.05 and inf<.001)
    ans['reconstruction']=lengths
    return ans
if __name__=='__main__':
    results=assess()
    with open('verdict.json','x') as f:json.dump(results,f,indent=2)
    print(json.dumps(results['restart'],indent=2))
