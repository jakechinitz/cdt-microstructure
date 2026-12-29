from junctions import *
import random
def controls():
    out=[];rng=random.Random(642592)
    for n in names:
        with open(n+'.bin','rb') as file:
            for sw in range(20,6001,20):
                j,N=struct.unpack('<ii',file.read(8));assert j==sw
                data=list(struct.iter_unpack('<15h',file.read(30*N)))
                if sw<=3000:continue
                A,s=spans(data);k=sum(v>1 for v in s.values())
                v=Counter(x for r in data for x in r[:5]);ids=sorted(v);rng.shuffle(ids)
                top=set(sorted(ids,key=v.get,reverse=True)[:k])
                t=loop_in(A,top)[0]
                rand=[loop_in(A,set(rng.sample(ids,k)))[0] for _ in range(5)]
                out.append(dict(name=n,sweep=sw,highest=t,**{f'r{i}':x for i,x in enumerate(rand)}))
        print(n,Counter(x['highest'] for x in out[-150:]),Counter(x[f'r{i}'] for x in out[-150:] for i in range(5)),flush=True)
    prev.save('controls.csv',out)
if __name__=='__main__':controls()
