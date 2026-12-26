from pathlib import Path
import json,sympy as sp,itertools,sys,time
here=Path(__file__).resolve().parent
def dataset():
    data=json.loads(sorted(here.glob('elimination_*json'))[-1].read_text())['forms']
    X={};old={}
    for z in data:
        for f,m,k in zip(z['nineQ'],z['ticks'],z['free']):
            if k:
                x=X[f]=sp.Symbol('q'+str(round(12*f)))
                if int(f)==f:
                    assert old.setdefault(x,int(f)-m*m)==int(f)-m*m
    return data,X,old
def run(number):
    data,X,old=dataset()
    p=list(set(sp.sympify(a['det']) for a in data)-{0})
    def reduce(subs):
        eq=sorted((f.xreplace(subs).expand() for f in p),key=lambda x:(len(x.free_symbols),x.count_ops()))
        xx=sorted(set(X.values())-set(subs),key=str)
        # Check simpler constraints first
        for l in [10,len(eq)]:
            g=sp.groebner(eq[:l],*xx,order='grevlex')
            if list(g)==[1]:return
        return list(g)
    for z in itertools.combinations(old,number):
        G=reduce({k:v for k,v in old.items() if k not in z})
        if G:print('possible',z,len(G),G[-5:],flush=True)
    print('done',number)
if __name__=='__main__':run(int(sys.argv[1]))
