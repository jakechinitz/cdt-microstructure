from read_histories import *
from collections import defaultdict
def w(v,b):
    x=v-b
    return x.sum(axis=1)**2/(x*x).sum(axis=1)
def order(v):
    z=v-v.mean(1,keepdims=True)
    adj=(z*np.roll(z,1,axis=1)).sum(1)/(z*z).sum(1)
    high=v.max(1,keepdims=True);low=v.min(1,keepdims=True)
    assert (low<high).all()
    j,p=np.nonzero(v==high)
    level=(high[j,0]+low[j,0])*.5
    total=0
    for direction in [-1,1]:
        u=v[j[:,None],(p[:,None]+direction*np.arange(10))%10]
        k=(u<=level[:,None]).argmax(1);idx=np.arange(len(k))
        total+=k-1+(u[idx,k-1]-level)/(u[idx,k-1]-u[idx,k])
    return np.bincount(j,total)/np.bincount(j),adj
def get(v,rng):
    m=v.min(axis=1,keepdims=True)
    f,a=order(v)
    u=rng.permuted(v,axis=1)
    assert np.array_equal(w(v,20),w(u,20))
    sf,sa=order(u)
    return np.stack([w(v,0),w(v,10),w(v,20),w(v,m),f,a,sf,sa,m[:,0],(m[:,0]<20).astype(float)],axis=1)
def main():
    rng=np.random.default_rng(122718)
    out=defaultdict(list)
    labels='w0 w10 w20 wmin connected adjacent shuffledConnected shuffledAdjacent minmean below20'.split()
    print(labels)
    with open('comparison.csv','x',newline='') as file:
        writer=csv.writer(file);writer.writerow(['skip','arm','start','frames','lowest',*labels])
        for arm,n,v in arrays():
            z=get(v,rng)
            for frac in [1/3,1/2]:
                b=z[int(frac*len(z)):]
                writer.writerow([frac,arm,n,len(b),min(b[:,-2]),*b.mean(0)])
                out[frac,arm].append(b.mean(0))
                if frac==1/3:print(arm,n,min(b[:,-2]),np.round(b.mean(0),3))
        for k,r in out.items():print(k,np.round(np.mean(r,axis=0),4))
    for h in [2.5,3.0,3.6,4.32]:
        x=np.arange(10)[None,:]-np.linspace(4.5,5.5,201)[:,None]
        v=20+100*np.cos(np.clip(x/h,-1,1)*np.pi/2)**3
        print('control',h,w(v,20).mean(),*[a.mean() for a in order(v)])
if __name__=='__main__':main()
