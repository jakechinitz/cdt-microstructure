"""All downward closed rank subsets at one anchor, modulo family permutations."""
from junction import *
def mask(r):return sum(q<<i for i,q in enumerate(r))
def move(m,p):return sum(1<<p[i] for i in range(4) if m>>i&1)
perms=list(itertools.permutations(range(4)))
def orbit(S):return {tuple(sorted(move(m,p) for m in S)) for p in perms}
def kids(S):
    for m in range(1,16):
        if m not in S and all(m^bit in S or m^bit==0 for bit in (1,2,4,8) if m&bit):
            yield tuple(sorted((*S,m)))
def enumerate_all():
    stack=[()];seen=set()
    while stack:
        S=stack.pop()
        if S in seen:continue
        seen.add(S);stack.extend(kids(S))
    return sorted(seen,key=lambda x:(len(x),x))
class Patch(Web):
    def __init__(self,S,R):
        self.S=set(S)|{0}
        super().__init__([(i,[O]) for i in range(4) if 1<<i in S],R,bounds=[O])
    def fit(self,X):
        # Filter the product before fitting or solving clocks. Preserve missing links.
        I=[i for i,(_,r) in enumerate(self.id) if mask(r) in self.S]
        remap={v:j for j,v in enumerate(I)}
        self.id=[self.id[i] for i in I]; self.ix={q:i for i,q in enumerate(self.id)}
        self.lab=self.lab[I];self.rad=self.rad[I]
        self.out={(remap[i],f):remap.get(j) for (i,f),j in self.out.items() if i in remap}
        return super().fit(X[I])
def attempt(S,R,search=False):
    w=Patch(S,R);P=w.pieces();a,b=w.isok(P)
    d=[i for i in range(4) if 1<<i in S]
    tag='direct';Q=P;bad=int((~(a&b)).sum())
    if bad:
        Q=None
        if len(d)==len(S):
            Q=repair(w,P,d);tag='template'
        elif search:
            for r in [.75,1.05]:
                with contextlib.redirect_stdout(io.StringIO()):Q=fill(w,P,r,1.95,maxsp=4.1,limit=2)
                if Q:tag='fill'+str(r);break
    row=dict(S='.'.join(map(str,S)) or '-',n=len(S),mult=len(orbit(S)),R=R,bad=bad,status='unknown',cost=None,volume=None,exterior=None)
    if Q:
        try:z=analyze(w,P,Q)
        except AssertionError:return row,None
        row.update(status=tag,cost=z['cost'],volume=z['volume'],exterior=z['exterior'] if 'exterior' in z else z.get('boundary'))
        return row,[sorted(set(P)-set(Q)),sorted(set(Q)-set(P))]
    return row,None
if __name__=='__main__':
    states=enumerate_all()
    reps=[s for s in states if s==min(orbit(s))]
    print(len(states),len(reps),flush=True)
    with open('ideal.csv','x',newline='') as out,open('witnesses.jsonl','x') as rec:
        for R in (3.4,4.):
            for S in reps:
                row,W=attempt(S,R,len(S)<=5)
                if not out.tell():writer=csv.DictWriter(out,fieldnames=row);writer.writeheader()
                writer.writerow(row);out.flush()
                print(row['S'],R,row['bad'],row['status'],row['cost'],flush=True)
                if W is not None:rec.write(json.dumps([R,S,*W])+'\n');rec.flush()
