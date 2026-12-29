from exact import *
from causal import clock_defects
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Independent universe tests'))
from shape import probe
def read(path,raw=False):
    K=set();labels={}
    for line in open(path):
        row=list(map(int,line.split()))
        assert len(row)==15
        S=tuple(sorted(row[:5]));assert len(set(S))==5 and S not in K
        K.add(S)
        for (i,j),q in zip(C(row[:5],2),row[5:]):
            a,b=sorted([i,j]);l=q if i==a else -q
            assert l in (-1,0,1) and labels.setdefault((a,b),l)==l
    T={e for e,x in labels.items() if x}
    if raw:return K,T,labels
    tag,d=check(K,T)
    assert tag=='ok' and len({d[e]*labels[e] for e in T})==1
    F={k:facets(K,k) for k in (1,2,3,4)}
    assert all(len(s)==2 for s in F[4].values())
    z=dict(N4=len(K),N0=len(F[1]),inconsistent_clock_faces=len(clock_defects(K,d)),peak=max(map(len,F[1].values())),peak_share=max(map(len,F[1].values()))/len(K),signs_consistent=True)
    for k in (2,3):
        exceed=[(len(s),len(facets(s,2)),len(facets(s,2))+len(set().union(*s))-(k==2)) for s in F[k].values()]
        z['degree'+str(k)]=max(a for a,b,c in exceed)
        z['risk'+str(k)]=sum(a<=40 and b<=64<c for a,b,c in exceed)
    print(z,flush=True)
    z['diagnostic']=probe(sorted(K))[0]
    print(z['diagnostic'],flush=True)
    return z
if __name__=='__main__':
    z=read('../../Free webs 2026-12-26/Whole universe/web1000.txt')
    with open('sample_check.json','x') as f:json.dump(z,f,indent=2)
