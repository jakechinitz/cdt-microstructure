from ensemble import *
from copy import deepcopy
def longer(out):
    logs=[];profiles={};out.mkdir()
    for delta,days in [(0,[271,273,340,408]),(-4,[272]),(4,[272])]:
        R=deepcopy(load())
        for r in R:
            assert r['end']<=34+delta
            r['L']+=delta
            for z in r['rules']:
                z['V']+=r['m']**3*delta
        for D in days:
            for j in (0,1):
                T=info(R,j,D,125,.001)
                for policy,mode in product(['both','distinct'],['count','action']):
                    r,prob=measure(T,j,D,125,.001,policy,mode)
                    r['packet']=34+delta
                    if not delta and D>=340:
                        key=f'd{D}_{j}_{policy}_{mode}'
                        avg,std,x=sample(T[0],prob,slices(R,j),D,497+len(logs),N=2048)
                        profiles[key]=np.array([avg,std]);r.update(x)
                    logs.append(r)
                    if mode=='action':print(delta,D,j,policy,r['classes'],round(r['episodes'],4),round(r['any_repeat'],4),flush=True)
                del T;gc.collect()
    csvout(out/'counts.csv',logs)
    np.savez_compressed(out/'profiles.npz',**profiles)
if __name__=='__main__':longer(root/datetime.now().strftime('long_%Y%m%d_%H%M%S'))
