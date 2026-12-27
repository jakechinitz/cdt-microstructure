import numpy as np,csv,itertools
from pathlib import Path
prior=Path(__file__).resolve().parents[1]/'Partial layers'
positions=list(itertools.product(range(2),repeat=3))
prev=[[i^(1<<b) for b in range(3) if i>>b&1] for i in range(8)]
def before(m,i):return sum((m>>j)&1 for j in prev[i])
design=np.array([[sum((m>>i&1) and before(m,i)==k for i in range(8)) for k in range(4)] for m in range(256)])
def check():
    exact=np.zeros(256)
    for x in csv.DictReader(open(prior/'main.csv')):exact[int(x['mask'])]=float(x['cost'])
    # fix from the four isolated final additions with 0 through 3 parents only
    g=[]
    for j in range(4):
        m=sum(1<<x for x in prev[7][:j])
        g.append(exact[m+128]-exact[m])
    g=np.array(g)
    out=design@g
    print(g,'cost err',max(abs(out-exact)),flush=True)
    errors=[];base=[];nf=0
    for m in range(256):
        for i in range(8):
            if m>>i&1:continue
            d=g[before(m,i)];base.append(d-(exact[m+(1<<i)]-exact[m]))
            for j in range(8):
                if m>>j&1 and i in prev[j]:
                    d+=g[before(m,j)+1]-g[before(m,j)]
            errors.append(d-exact[m+(1<<i)]+exact[m])
    print(len(errors),max(abs(np.array(errors))),sum(abs(np.array(base))>1e-7),max(abs(np.array(base))))
    with open('single.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow(['mask','true','table','error']);w.writerows(zip(range(256),exact,out,exact-out))
    return g,exact
if __name__=='__main__':check()
