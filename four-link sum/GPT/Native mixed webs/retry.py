from native import *
if __name__=='__main__':
    w=build(range(3));P=w.pieces()
    for r,s in [(.75,1.95),(1.05,1.95),(1.22,2.12),(1.42,2.25)]:
        for seed in (0,1):
            print(r,s,seed,flush=True)
            Q=fill(w,P,r,s,maxsp=4.1,limit=8,seed=seed)
            if Q:
                print(verify(w,P,Q),flush=True)
                import json
                with open(f'three_{r}_{seed}.json','x') as f:json.dump(Q,f)
            else:break
        if Q: break
