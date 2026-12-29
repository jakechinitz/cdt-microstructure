from audit import *
from statistics import mean
def movement(name):
    fr=rows(name,'frames');lo=rows(name,'local')
    assert len(fr)==1505
    z=np.array([float(r['A']) for r in fr]).reshape(301,5)
    w=np.array([int(r['walker']) for r in fr]).reshape(301,5)
    y=np.take_along_axis(z,np.argsort(w,axis=1),axis=1)
    b=np.array([float(r['trial']) for r in lo if r['slot']=='2'])
    assert np.allclose(b,y[np.arange(1,301),w[:-1,2]])
    # Exact decomposition before and after exchange, using the same time order.
    d=(b-z[:-1,2])[150:];e=(z[1:,2]-b)[150:]
    assert np.allclose(d+e,np.diff(z[150:,2]))
    def rms(t):return np.sqrt(np.mean(t**2))
    ch=w[151:,2]!=w[150:-1,2]
    return dict(run=name,switched=sum(ch),unchanged=sum(~ch),rms_local=rms(d),rms_swap=rms(e),rms_net=rms(d+e),swap_absolute_fraction=sum(abs(e))/(sum(abs(d))+sum(abs(e))),mean_range=mean(np.ptp(y,axis=0)),mean_late_range=mean(np.ptp(y[151:],axis=0)))
if __name__=='__main__':
    a=list(map(movement,names))
    with open('movement.csv','x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=a[0]);w.writeheader();w.writerows(a)
    for r in a:print(r['run'],r['switched'],round(r['swap_absolute_fraction'],3))
