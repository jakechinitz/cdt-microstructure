"""Independent zero-vacuum smooth evolution. Check the same initial family."""
from crossing import *
if __name__=='__main__':
    out=output('reference')
    for n in (13,17):
        z=start(n)
        c=Control(8.)
        rows=[]
        reach=0.
        last=1/8
        begin=time.perf_counter()
        for j in range(41):
            if j:
                for _ in range(4):z=c.step(z,0,.1)
            b=c.readings(z,0)
            speed=1/(b['max_spacing']*n)
            if j:reach+=.4*min(speed,last)
            last=speed
            rows.append(dict(t=.4*j,reach=reach,**b))
            if j%5==0:print(n,j,round(reach,3),b['energy'],b['momentum'],flush=True)
            if j in (5,10,12):np.save(out/f'n{n}_j{j}.npy',z)
            if max(b['energy'],b['momentum'])>.05 or reach>=1:break
        write(out/f'n{n}.json',dict(rows=rows,seconds=time.perf_counter()-begin))
