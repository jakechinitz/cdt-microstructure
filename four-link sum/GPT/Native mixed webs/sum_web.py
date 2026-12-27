from arrows import *
from sampler import sample
def get_tables():
    trials=list(map(json.loads,open('count_ties.jsonl')))
    sw=list(map(json.loads,open('symmetric.jsonl')))
    sw.extend([list(map(json.loads,open('prefer.jsonl')))[-1]])
    tab={}
    for S in [(),(1,),(1,2)]:
        w,P,Q=lookup(S)
        tab[S]=[analyze(w,P,Q)['total']]
    for z in sw:
        S=tuple(z['S'])
        if z.get('tie_status')!=2:continue
        w=Patch(S,4.);P=w.pieces();a=z['first']
        Q=apply(w,P,Patch(S,z['R']),a['old'],a['new'])
        tab[S]=[analyze(w,P,Q)['total']]
    for x in trials:
        assert x['exhausted']
        S=tuple(x['S']);L=[x['first'],x['second']]+x['more']
        tab[S]=[a['stats']['total'] for a in L]
        if len(S)==7:
            yield ('narrow',tab.copy())
    yield ('wider',tab.copy())
def check(tab,rule,beta,seed):
    classes={s:S for S in tab for s in orbit(S)}
    states=sorted(classes,key=lambda k:(len(k),k))
    idx={s:i for i,s in enumerate(states)}
    moves=sorted(set.union(*map(set,states)))
    to=np.array([[idx.get(tuple(sorted(set(s)^{m})),idx[s]) for m in moves] for s in states])
    assert np.all(to[to,np.arange(len(moves))]==np.arange(len(states))[:,None])
    seen={0}
    for _ in states:seen.update(to[list(seen)].ravel())
    assert len(seen)==len(states)
    W={}
    for S,L in tab.items():
        mult=len(orbit(S))
        # labelled weights per address. Projection to classes follows orbit-stabilizer.
        x=np.exp(beta*(np.array(L)-tab[()][0]))
        W[S]=x.sum()/(len(L) if rule.startswith('mean') else 1)/(mult if rule.endswith('class') else 1)
    p=np.array([W[classes[s]] for s in states]);p/=p.sum()
    acc=np.minimum(1,p[to]/p[:,None])
    flux=acc*p[:,None]*.8/len(moves)
    err=abs(flux-flux[to,np.arange(len(moves))]).max()
    tv=[.5*abs(sample(to,acc,i,seed+t)-p).sum() for t,i in enumerate([0,len(p)-1])]
    assert err<1.e-12 and max(tv)<.02
    n=np.array(list(map(len,states)))
    return dict(rule=rule,beta=beta,states=len(states),classes=len(tab),edges=int((to!=np.arange(len(p))[:,None]).sum()//2),mean=p@n,sd=np.sqrt(p@((n-p@n)**2)),p4=p[idx[1,2,4,8]]/p[n==4].sum(),p7=p[n==7].sum(),flux=err,tv0=tv[0],tv7=tv[1])
if __name__=='__main__':
    j=0
    with open('sum_web.csv','x',newline='') as out,open('sum_inputs.jsonl','x') as inputs:
        for name,tab in get_tables():
            inputs.write(json.dumps([name,sorted(tab.items())])+'\n');inputs.flush()
            for rule in ('mean_class','sum_class','mean_sym','sum_sym'):
                for beta in [0.,.0459,.0768]:
                    a=check(tab,rule,beta,271000+j);j+=2
                    a['domain']=name
                    if not out.tell():wr=csv.DictWriter(out,fieldnames=a);wr.writeheader()
                    wr.writerow(a);out.flush()
                    if beta==.0768:print(name,rule,a['p4'],a['mean'],flush=True)
