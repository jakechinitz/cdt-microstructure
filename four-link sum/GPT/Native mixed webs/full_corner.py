from arrows import *
def compare(a,b):
    def graph(z):return set(e for p in z for e in comb(p,2))
    return len(set(a)-set(b)),len(graph(a)-graph(b))
if __name__=='__main__':
    rec=next(x for x in map(json.loads,open('count_ties.jsonl')) if len(x.get('S',[]))==7)
    S=tuple(rec['S']);sm=Patch(S,4.)
    with open('triple_replay.jsonl','x') as out:
        for R in [4.,4.5]:
            w=Patch(S,R);P=w.pieces()
            ts=[];ext=[]
            for z in [rec['first'],rec['second'],*rec['more']]:
                Q=apply(w,P,sm,z['old'],z['new'])
                assert Q
                a=analyze(w,P,Q)
                B,L,_=measures(w,Q);ext.append((B,L))
                g=list(autos(w,S))
                assert symmetry(Q,g)==len(g)
                extra=[(mask(t),len(w.pv[i]),len(w.nb[i])) for i,(v,t) in enumerate(w.id) if any(t)]
                row=dict(R=R,group=len(g),stats=a,delta=[compare(Q,q) for q in ts],degrees=extra)
                ts.append(Q)
                print(R,a['cost'],a['volume'],row['delta'],extra,flush=True)
                out.write(json.dumps(row)+'\n');out.flush()
            assert all(b==ext[0] for b in ext)
