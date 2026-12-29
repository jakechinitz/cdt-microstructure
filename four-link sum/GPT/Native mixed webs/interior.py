from transplant import *
if __name__=='__main__':
    data=[json.load(open('pair.json'))]+[x for x in map(json.loads,open('choices.jsonl')) if x['kind']=='alternative' and len(x['S'])==sum(1 for j in x['S'] if j in [1,2,4,8])]
    with open('interior.csv','x',newline='') as out:
        for R in [4.,4.5]:
            for z in data:
                S=tuple(z['S']);w=Patch(S,R);P=w.pieces();sm=Patch(S,3.4)
                Q=apply(w,P,sm,z['old'],z['new'])
                if not Q:print('cannot transfer',R,S,flush=True);continue
                a=analyze(w,P,Q)
                ref=repair(w,P,[i for i in range(4) if (1<<i) in S]) if S!=(1,2,3) else None
                d=None
                if ref:
                    B,L,h=measures(w,ref)
                    T,U,_=measures(w,Q)
                    assert B==T and L==U
                    d=a['total']-h['total']
                rec=dict(R=R,S='.'.join(map(str,S)),change=d,**a)
                print(R,S,a['cost'],d,flush=True)
                if not out.tell():wr=csv.DictWriter(out,fieldnames=rec);wr.writeheader()
                wr.writerow(rec);out.flush()
