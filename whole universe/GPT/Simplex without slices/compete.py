"""Two equal-volume alternatives from a common parent."""
from try_moves import candidates
from edge_move import *
K,T=seed()
def pair(K,T,exclude):
    for old,new,flip in candidates(K,T,2):
        if any(set(s)&exclude for s in old):continue
        J=(K-old)|new;U=T|flip
        if check(J,U)[0]!='ok':continue
        assert (J-new)|old==K and U-flip==T
        return J,U,dict(old=sorted(old),new=sorted(new),flip=sorted(flip))
J,U,a=pair(K,T,set())
H,W,b=pair(J,U,set().union(*a['old']))
B,C,m=refine(K,T,(0,5))
x=observables(B,C);y=observables(H,W)
assert x['N4']==y['N4'] and x['N0']==y['N0']+1
ratio=math.exp(x['lnW']-y['lnW'])
assert abs(ratio-4)<1e-9
print(x,y,ratio)
with open('compete.json','x') as f:json.dump(dict(moves=[a,b],split=x,pair=y,ratio=ratio),f,indent=2)
