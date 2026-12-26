"""Repeat the two narrowest pulse tests at increasingly fine resolutions."""
from verify import *
if __name__=='__main__':
    t=Moment(kind='delta');out=folder('resolve');om=2*np.pi/L*np.sqrt(np.linalg.inv(G)[0,0])
    for n in map(int,sys.argv[1:]):
        ms,hw=simulate(t,n)
        for width in ([.045,.025] if n<100 else [.025]):
            y=run(t,ms,hw,16,True,True,width,target(t,om,True,width))
            print(n,width,y['end'],y['peak'],flush=True);save(out/f'n{n}_{width}.json',y)
