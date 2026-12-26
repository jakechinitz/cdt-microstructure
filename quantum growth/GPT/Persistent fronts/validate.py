import sys,itertools,csv,collections,time
from motif import *
sys.path.insert(0,str(root))
from cost2 import bend2,Web
import volume
def verify(name,S):
    assert ideal(S)
    w=Web('plain','mirror',1,cells=S,R=3.3)
    P=w.pieces()
    a,b=w.isok(P)
    c,v=predict(S)
    # Reuse the exact web for the independent metric evaluation
    volume.sites=S
    volume.Web=lambda *args,**kw:w
    r=volume.vol(((1<<len(S))-1,3.3))
    y=bend2(w,P,S,0)
    return dict(name=name,n=len(S),bad=(~(a&b)).sum(),pieces=len(P),cost=y[0],prediction=c,costerror=abs(c-y[0]),volume_error=max(abs(v-np.array(r[6:]))),outer=r[3])
if __name__=='__main__':
    tests={}
    for size in [(3,2,1),(3,2,2),(3,3,2),(3,3,3),(4,2,2),(4,3,2)]:
        tests[''.join(map(str,size))]=list(itertools.product(*map(range,size)))
    for t in (2,3,4):
        tests['cone'+str(t)]=[x for x in itertools.product(range(t+1),repeat=3) if sum(x)<=t]
    tests['ragged']=[x for x in tests['432'] if x[0]+2*x[1]+x[2]<=5]
    with open('validation.csv','x',newline='') as f:
        for i,(name,S) in enumerate(tests.items()):
            row=verify(name,S)
            if not i:
                w=csv.DictWriter(f,fieldnames=list(row))
                w.writeheader()
            w.writerow(row)
            print(*row.values(),flush=True)
            f.flush()
