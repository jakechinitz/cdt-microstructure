"""Descriptive checks on other saved webs. No additional gravity decisions."""
from conditional_checked import *
def records(p,kind):
    pair=[[],[]]
    with p.open() as stream:
        for i,l in enumerate(stream,1):
            if kind=='old':
                if i%200:continue
                q=json.loads(l)
                if q['sw']>900800:pair[0].append(q['prof'])
            else:
                if i%50:continue
                q=json.loads(l)
                if q['sweeps']>100000:
                    for j in (0,1):pair[j].append(q['slots'][j]['V'])
    return [np.array(x,float)/2 for x in pair if x]
def run(name,P,cut):
    assert P.shape[0]==500
    X,w,t=features(P,cut,96,'symmetric')
    d=estimate(X,w,t,2)
    d['by_quarter']=[]
    for j in range(4):
        take=(t//125==j)
        sub=estimate(X[take],w,(t[take]%125)*4,2)
        d['by_quarter'].append(sub['k1'])
    d['cut']=cut
    d['local_raw']=raw(P)
    print(name,round(d['k1'],5),round(max(d['se'].values()),5),np.round(d['by_quarter'],4),round(d['local_raw']['k1'],5),flush=True)
    return d
if __name__=='__main__':
    D={}
    for name in ('C40','C40B','C15','C15B'):
        P=records(root/'r5_200k_2026-12-27'/name/'profile.jsonl','old')[0]
        D[name]=run(name,P,800)
    for name,P in zip(['fresh8171','fresh3299'],records(root/'exchange5_Ofresh200k01/exchange.jsonl','fresh')):
        D[name]=run(name,P,400)
    for name,P in zip(orig.NAMES,records(root/'ordinary5_Grown32k01/measurement/profiles.jsonl','fresh')):
        D[name]=run(name,P,400)
    for name,P in zip(orig.NAMES,records(root/'ordinary5_Fresh16kFrozen01/measurement/profiles.jsonl','fresh')):
        D[name+'-parent']=run(name+'-parent',P,200)
    save('across.json',D)
