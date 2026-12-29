from causal import *
from itertools import product
import json,csv
def candidates(c,T,k):
    # All labelled moves, with every new edge choice
    stars=defaultdict(set)
    for s in c:
        for f in pairs_of(s,6-k):stars[f].add(s)
    faces={f for s in c for f in pairs_of(s,k)}
    for f,old in sorted(stars.items()):
        if len(old)!=k:continue
        b=set().union(*old)-set(f) if k!=1 else {1+max(max(s) for s in c)}
        if len(b)!=k or tuple(sorted(b)) in faces:continue
        new={tuple(sorted((set(f)|b)-{v})) for v in f}
        changed={e for s in new for e in edges(s)}-{e for s in old for e in edges(s)}
        changed=sorted(changed)
        for vals in product([0,1],repeat=len(changed)):
            yield old,new,{e for e,a in zip(changed,vals) if a}
def run(nt=4):
    c,T=seed(nt);saved=set()
    with open(f'trials{nt}.csv','x',newline='') as out,open(f'examples{nt}.jsonl','x') as examples:
        for a in (1,7):
            tag,val=check(c,T,a)
            assert tag=='ok' and not clock_defects(c,val)
            for k in (0,1,2,3):
                cnt=Counter()
                if k==0:probes=((set(),set(),{e}) for e in sorted({e for s in c for e in edges(s)}))
                else:probes=candidates(c,T,k)
                for old,new,flip in probes:
                    K=(c-old)|new;L=T^flip
                    changed=old|new if k else {s for s in c if flip.intersection(edges(s))}
                    if any((d:=split(s,L)) is None or a==7 and 0 in d.values() for s in changed&K):
                        cnt['type']+=1;continue
                    status,x=check(K,L,a,dirty_faces(changed))
                    if status=='ok':
                        n=len(clock_defects(K,x))
                        status='curl' if n else 'flat_clock'
                        if (a,k,status) not in saved:
                            assert check(K,L,a)[0]=='ok'
                            assert check((K-new)|old,L^flip,a)[0]=='ok'
                            assert ((K-new)|old,L^flip)==(c,T)
                            rec=dict(nt=nt,alpha=a,k=k,old=sorted(old),new=sorted(new),toggle=sorted(flip),curl=n)
                            examples.write(json.dumps(rec)+'\n');examples.flush();saved.add((a,k,status))
                    cnt[status]+=1
                z=dict(alpha=a,k=k,total=sum(cnt.values()),**{i:cnt[i] for i in ('type','wall','time_orientation','edge_orientation','triangle','edge','vertex','flat_clock','curl')})
                assert sum(list(z.values())[3:])==z['total']
                print(a,k,cnt,flush=True)
                if not out.tell():wr=csv.DictWriter(out,fieldnames=z);wr.writeheader()
                wr.writerow(z);out.flush()
if __name__=='__main__':run()
