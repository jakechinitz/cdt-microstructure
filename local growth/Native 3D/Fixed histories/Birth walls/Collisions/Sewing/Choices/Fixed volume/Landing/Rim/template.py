from stars import *
from sorter import get
def target():
    R=[get(n) for n in (5,6,7)]
    return {k: (R[2].get(k,0)-2*R[1].get(k,0)+R[0].get(k,0))//2 for k in set().union(*R) if R[2].get(k,0)-2*R[1].get(k,0)+R[0].get(k,0)}
def label(g,s):
    q=s+g['T']**2/9
    return np.round(9*q,6)
def expr(g,a):
    x,r=g['pts'][a];n=g['n']
    c=x[:3]+((x[3]-sum(x[:3]))%n,)
    return c,r,x[3]-8-sum(c),int(g['tt'][a]-x[3]),int(g['missing'][a])
def key(g,k):
    a,b=g['edges'][k]
    return int(g['T'][k]),round(float(g['seed'][k]),6),int(g['full'][k])
def run(n):
    g=gather(n);s=resolve(g)[0];p=g['pi'];v=g['V'];q=label(g,s)
    S=Counter()
    for z,c in target().items():
        for h,x in z[5]:S[x]+=c
    print('forms',len(S),'weight distribution',Counter(S.values()))
    u=np.unique(np.array(list(S)).ravel())
    keys=defaultdict(set)
    printed=set()
    for r in np.flatnonzero((g['unit'][p]<0).any(axis=1)):
        a=p[r];f=tuple(q[a].tolist())
        if f not in S:continue
        for k in a:
            if g['unit'][k]<0:keys[q[k]].add(key(g,k))
        if f in printed:continue
        printed.add(f)
        if len(printed)<=16:
            print(S[f],f)
            print(*[expr(g,h) for h in v[r]])
    print('free',[(float(y),x) for y,x in keys.items()])
if __name__=='__main__':run(int(sys.argv[1]))
