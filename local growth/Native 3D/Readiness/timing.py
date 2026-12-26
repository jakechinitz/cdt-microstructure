"""Wall-clock calibration only, Lambda=0. Also check inversion sensitivity of forces."""
from crossing import *

def inv(x):
    return np.roll(np.flip(x,axis=AX),(1,1,1),axis=AX)

def parity(n,state):
    # All components transform with two indices under inversion.
    w=Fast(n,8)
    c=Control(8)
    a=w.acceleration(*state,0)
    b=inv(w.acceleration(*[inv(x) for x in state],0))
    ref=sample(c.acceleration(*sample(state,n+1),0)[None],n)[0]
    def rms(x):return np.sqrt(np.mean(x*x))
    return dict(n=n,rms=rms(a-ref),symmetric_part=rms((a+b)/2-ref),
                odd_part=rms((a-b)/2),reference=rms(ref))

if __name__=='__main__':
    out=output('timing')
    qualify()
    sample_data=start(19)
    for _ in range(10):sample_data=Control(8.).step(sample_data,0,.1)
    checks=[parity(n,sample(sample_data,n)) for n in (16,20,24,32)]
    print(checks,flush=True)
    write(out/'inversion.json',checks)
    rows=[]
    for n in (32,40):
        w=Fast(n,8.)
        z=sample(sample_data,n)
        costs=[]
        for j in range(3):
            t=time.perf_counter()
            z=w.step(*z,0,.25*w.dx)
            costs.append(time.perf_counter()-t)
        t=time.perf_counter()
        w.readings(*z,0)
        Control(8.).readings(sample(z,n+1),0)
        diagnostics=time.perf_counter()-t
        data=dict(n=n,seconds=costs,diagnostics=diagnostics)
        print(data,flush=True)
        rows.append(data)
    write(out/'costs.json',rows)
