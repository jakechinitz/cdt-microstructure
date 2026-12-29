from support import *
def source(n):
    with open('../Grouped contacts/'+n+'_on.bin','rb') as f:
        for j in range(1,301):
            k,m=struct.unpack('<ii',f.read(8));assert k==20*j
            data=list(struct.iter_unpack('<15h',f.read(30*m)))
            p=phase(data);V=np.bincount(p,minlength=10)
            U=[set() for _ in range(10)]
            for i,row in zip(p,data):U[i].update(row[:5])
            yield [n,k,*V,*map(len,U)]
        assert not f.read(1)
if __name__=='__main__':
    if not Path('holdout.csv').exists():
        data=[r for n in names for r in source(n)]
        with open('holdout.csv','x',newline='') as f:
            writer=csv.writer(f);writer.writerow(['start','sweep']+[q+str(i) for q in 'VU' for i in range(10)]);writer.writerows(data)
    rows=list(csv.reader(open('holdout.csv')))[1:]
    X,Y=[np.array([harm(ints(v[j:j+10])) for v in rows]).reshape(4,300) for j in [12,2]]
    def score(x,y,b):return 1-(abs(y-b*x)**2).sum()/(abs(y)**2).sum()
    print('complex projection, slope fixed from Replica exchange',score(X,Y,1.6401166806664595))
    for lag in [1,5,25,50]:
        x,y=[abs(a[:,lag:])-abs(a[:,:-lag]) for a in [X,Y]]
        print('lag',lag*20,'sweeps. Fixed within-walker slope. Pooled then by start',np.round([score(x,y,1.2448911925758335)]+[score(i,j,1.2448911925758335) for i,j in zip(x,y)],3))
        print('fitted slope, explained',fit(x,y,x,y))
    print('mean simplex count divided by mean support',np.mean([sum(ints(r[2:12]))/sum(ints(r[12:])) for r in rows]))
