from arrows import *
def stats(w,Q,T):
    pq,pt=({z for p in q for z in comb(p,2)} for q in (Q,T))
    def profile(edges):
        c=collections.Counter()
        for i,j in edges:
            if w.tick[i]>w.tick[j]:i,j=j,i
            f=w.fwd(i).get(j);path=f or w.ways(i,j,True)
            c[str((bool(f),int(w.tick[j]-w.tick[i]),len(path),round(w.sp(i,j),5)))]+=1
        return dict(c)
    return len(set(Q)-set(T)),profile(pq-pt),profile(pt-pq)
if __name__=='__main__':
    with open('replay.jsonl','x') as out:
        for R in (4.,4.5):
            for z in map(json.loads,open('symmetric.jsonl')):
                if 'second' not in z:continue
                S=tuple(z['S']);w=Patch(S,R);P=w.pieces();sm=Patch(S,z['R'])
                Q,T=[apply(w,P,sm,z[v]['old'],z[v]['new']) for v in ('first','second')]
                g=list(autos(w,S))
                assert all(symmetry(A,g)==len(g) for A in (Q,T))
                h=analyze(w,P,Q);a=analyze(w,P,T)
                diff=check_actions(w,P,Q,T)
                facts=stats(w,Q,T)
                print(S,R,h['cost'],a['cost'],diff,facts,flush=True)
                out.write(json.dumps(dict(S=S,R=R,diff=diff,a=h,b=a,changed=facts))+'\n');out.flush()
            z=next(map(json.loads,open('orbit_checks.jsonl')))
            w,P,Q=lookup(tuple(z['S']),R);f=z['orbit_flip']
            T=apply(w,Q,Patch(tuple(z['S']),4.),f['removed'],f['added'])
            assert symmetry(T,list(autos(w,tuple(z['S']))))==z['group']
            d=check_actions(w,P,T,Q)
            assert abs(d['total']-f['total'])<1e-7
            print('orbit',R,d,flush=True);out.write(json.dumps(dict(orbit=True,R=R,diff=d))+'\n');out.flush()
