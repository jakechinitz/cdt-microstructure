from validate import *
import struct
def harm(x):return np.fft.fft(x)[1]/sum(x)
def fit(x,y,xx,yy):
    a=np.vdot(x,y).real/np.vdot(x,x).real
    return a,1-np.sum(abs(yy-a*xx)**2)/np.sum(abs(yy)**2)
def summarize(X,Y):
    for i,n in enumerate(names):
        m=np.arange(4)!=i
        a,r=fit(X[m],Y[m],X[i],Y[i])
        print(n,round(a,3),round(r,3),round(np.corrcoef(abs(X[i]),abs(Y[i]))[0,1],3))
    print('pooled',fit(X,Y,X,Y))
def read(n):
    stem='../Replica exchange/'+n+'_on'
    labels=list(csv.DictReader(open(stem+'.frames')))
    with open(stem+'.bin','rb') as f:
        for t in range(2,301,2):
            k,m=struct.unpack('<ii',f.read(8))
            r=labels[5*t+2];assert k==t*10 and int(r['round'])==t and int(r['slot'])==2
            data=list(struct.iter_unpack('<15h',f.read(30*m)))
            p=phase(data);V=np.bincount(p,minlength=10)
            assert list(V)==[int(r['b'+str(i)]) for i in range(10)]
            U=[set() for _ in range(10)]
            for j,row in zip(p,data):U[j].update(row[:5])
            yield [n,t,int(r['walker']),*V,*map(len,U)]
        assert not f.read(1)
if __name__=='__main__':
    if not Path('supports.csv').exists():
        data=[r for n in names for r in read(n)]
        with open('supports.csv','x',newline='') as f:
            writer=csv.writer(f);writer.writerow(['start','round','walker']+[q+str(i) for q in 'VU' for i in range(10)]);writer.writerows(data)
    rows=list(csv.reader(open('supports.csv')))[1:]
    X,Y=[np.array([harm(ints(v[j:j+10])) for v in rows]).reshape(4,150) for j in [13,3]]
    summarize(X,Y)
    # Within-walker centered amplitude fits to separate persistent differences from changes.
    w=np.array([int(v[2]) for v in rows]).reshape(4,150)
    def center(Z):
        z=abs(Z)
        for i in range(4):
            for j in np.unique(w[i]):z[i,w[i]==j]-=z[i,w[i]==j].mean()
        return z
    print('within walkers')
    summarize(center(X),center(Y))
    for i,n in enumerate(names):print(n,abs(X[i,-1]),abs(Y[i,-1]))
