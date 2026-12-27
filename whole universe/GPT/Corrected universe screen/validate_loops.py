import winding as w
from causal import seed
import random
from pathlib import Path
def test():
    old=w.read
    rng=random.Random(24994)
    try:
        for n in (3,4,6,8,16):
            K,T=seed(n)
            v=rng.sample(range(50,20000),n*5)
            J={tuple(sorted(v[i] for i in s)) for s in K}
            U={tuple(sorted(v[i] for i in e)) for e in T}
            times={x:i//5 for i,x in enumerate(v)}
            for rev in [1,-1]:
                L={(i,j):(0 if times[i]==times[j] else rev if (times[j]-times[i])%n==1 else -rev) for s in J for i,j in w.combinations(s,2)}
                w.read=lambda *_:(J,U,L)
                r=w.lengths(Path('seed'))
                assert r['shortest']==r['timelike_loop']==n
            print(n,'ok')
    finally:w.read=old
if __name__=='__main__':test()
