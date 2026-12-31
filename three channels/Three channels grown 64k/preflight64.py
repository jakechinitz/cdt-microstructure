"""Deterministic comparison only. Scratch states and outputs separate from all production."""
from queue64 import *
def test():
    psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
    check(not RUN.exists() and not LOCK.exists(),'preflight only')
    report=p/('r3Fast64Validation_'+dt.datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    report.mkdir()
    log('validation directory',report)
    tests=preflight()
    d.write(report/'replay.json',tests)
    X,streams,rng=unpack(PARENT)
    old=read(PARENT/'verified.json')
    seeds=check_parent()
    meta=checkpoint(report,0,X,streams,rng)
    check(all(meta[k]==old[k] for k in ['items','streams','random']),'parent checkpoint handoff')
    with ThreadPoolExecutor(2) as pool:
        st,row=batch(X,K,seeds,streams,'ramp',4,pool)
        checkpoint(report,4,X,st,rng)
        Y,st2,gen2=unpack(report/'block_00000004')
        check(st==st2 and gen2.bit_generator.state==rng.bit_generator.state,'restart state')
        z=batch(X,K,seeds,st,'ramp',8,pool)
        zz=batch(Y,K,seeds,st2,'ramp',8,pool)
        check(z==zz,'continuation mismatch')
        for i in range(2):
            equal(X[i],Y[i])
            ref=state(arr(PARENT/f'{i}.npz'),i,Geometry)
            s=streams[i]
            for end,(ss,rec) in [(4,(st,row)),(8,z)]:
                s,c,stats=four(ref,K,seeds[i],s,'ramp',end)
                check(s==ss[i] and c==[x[i] for x in rec['counts']] and stats==rec['stats'][i] and d.state(ref)==rec['slots'][i],'batch')
            equal(X[i],ref)
    d.write(report/'validated.json',dict(engine=identity(),tests=tests,checkpoint=True,
           validation=str(report),queue=sha(HERE/'queue64.py'),time=now()))
    log('PASS test-only validation',report)
if __name__=='__main__':test()
