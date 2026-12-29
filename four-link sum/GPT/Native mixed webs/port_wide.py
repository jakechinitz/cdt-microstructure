from ports import *
from open_rank import *
if __name__=='__main__':
    with open('port_wide.csv','x',newline='') as out:
        for a,b in [(1,1),(3,5),(15,15)]:
            z=around(a,b,4.)
            if not out.tell():wr=csv.DictWriter(out,fieldnames=z);wr.writeheader()
            wr.writerow(z);out.flush()
            print(z,flush=True)
        z=json.load(open('rank_witness.json'));s=tuple(z['S'])
        w=Free(s,4.5);P=w.pieces()
        Q=apply(w,P,Free(s,3.4),z['old'],z['new'])
        assert Q;v=check(w,P,Q)
        with open('rank_wide.json','x') as f:json.dump(v,f)
        print(v,flush=True)
