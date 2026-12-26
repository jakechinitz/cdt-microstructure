import itertools,numpy as np
from scipy.linalg import expm
def run(targets,B,t):
    S=set()
    for T in targets:
        for k in range(B+1): S|={frozenset(c) for c in itertools.combinations(T,k)}
    S=sorted(S,key=lambda x:(len(x),sorted(x)));ix={s:i for i,s in enumerate(S)};d={s:sum(s<=T for T in targets) for s in S};H=np.zeros((len(S),)*2)
    for s in S:
        for e in set().union(*targets)-s:
            u=s|{e}
            if u in ix: H[ix[u],ix[s]]=H[ix[s],ix[u]]=(d[u]/d[s])**.5
    v=expm(-1j*t*H)[:,0];return len(S),sum(abs(v[ix[T]])**2 for T in targets)
al=[frozenset(zip(range(3),p)) for p in itertools.permutations(range(3))]
silly=[frozenset({(0,0),(0,1),(0,2)}),frozenset({(0,0),(1,1),(2,2)}),frozenset({(5,5),(0,1),(9,9)}),frozenset({(0,0),(1,1),(7,3)})]
for nm,T,B in (('all matchings of 3+3',al,3),('a silly made-up list',silly,3),('one single target',al[:1],3),('four connections, two targets',[frozenset(range(4)),frozenset(range(3,7))],4)):
    print(nm,[('t %.2f'%t,'P %.6f'%run(T,B,t)[1],'sin^%d %.6f'%(2*B,np.sin(t)**(2*B))) for t in (.6,1.2,np.pi/2)])
