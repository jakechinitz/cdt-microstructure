from transplant import *
if __name__=='__main__':
    S=(1,2,3,4)
    w4=Patch(S,4.)
    reps=[x for x in map(json.loads,open('transfers.jsonl')) if tuple(x['S'])==S]
    assert len(reps)==2
    with open('sign.csv','x',newline='') as out:
        for R in (4.,4.5):
            w=Patch(S,R);P=w.pieces();ref=Patch((1,2,4,8),R)
            A=ref.pieces();B=repair(ref,A,range(4));h=analyze(ref,A,B)
            exterior=[]
            for x in reps:
                Q=apply(w,P,w4,x['old'],x['new']);z=analyze(w,P,Q)
                bd,metric,_=measures(w,Q);exterior.append((bd,metric))
                diff=z['cost']-h['cost']
                for beta in [.0459,.0768]:
                    p=1/(1+np.exp(beta*diff))
                    row=dict(R=R,source=x['source'],beta=beta,arms=h['cost'],corner=z['cost'],delta=diff,P_arms=p,volume_arms=h['volume'],volume_corner=z['volume'],outer_arms=h['boundary'],outer_corner=z['boundary'])
                    if not out.tell():wr=csv.DictWriter(out,fieldnames=row);wr.writeheader()
                    wr.writerow(row);out.flush()
                    print(R,beta,diff,p,flush=True)
            assert exterior[0]==exterior[1]
