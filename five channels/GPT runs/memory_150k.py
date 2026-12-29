"""Offline identity checks. No effect on the simulation or its thresholds."""
from pathlib import Path
from collections import Counter
import gzip,json,sys,itertools,ctypes
sys.dont_write_bytecode=True
ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
here=Path(__file__).resolve().parent
h=Path('C:/cdt_phase_test/large_volume_2026-12-08/runs')
w=Path('C:/cdt_phase_test/r5_200k_2026-12-27')
def get(p):
    f=gzip.open if p.suffix=='.gz' else open
    with f(p,'rb') as stream:
        buf=bytearray()
        while True:
            b=stream.read(2**20)
            if not b:raise ValueError(p)
            i=len(buf)
            buf.extend(b)
            pos=buf.find(b'"nbr"',max(0,i-10))
            if pos>=0:break
    t=buf.index(b'"pent"')
    v={int(k):l for k,l in json.loads(buf[buf.index(b'{',buf.index(b'"vtime"')):buf.rindex(b'}',0,t)+1]).items()}
    j=buf.index(b'{',t)+1
    end=buf.rindex(b'}',0,pos)
    c=Counter()
    while j<end:
        k=buf.find(b']',j+500000,end)
        if k<0:k=end-1
        row=json.loads(b'{'+buf[j:k+1]+b'}')
        c.update(itertools.chain.from_iterable(row.values()))
        j=k+2
    assert set(c)==set(v) and sum(c.values())%5==0
    return c,v
def report(a,b):
    x,t=a
    y,u=b
    start=[k for k,_ in x.most_common(10)]
    final=[k for k,_ in y.most_common(10)]
    assert all(t[k]==u[k] for k in x.keys()&y.keys())
    return dict(n0=len(x),n1=len(y),retained=len(x.keys()&y.keys()),top10_retained=sum(k in y for k in start),top10_overlap=len(set(start)&set(final)),endtop10_old=sum(k in x for k in final),max0=start[0],max1=final[0],max0_layer=t[start[0]],max1_layer=u[final[0]],max0_end_order=y[start[0]],max0_order=x[start[0]],max1_order=y[final[0]],top_at_start=[[k,t[k],x[k],y[k]] for k in start],top_at_end=[[k,u[k],x[k],y[k]] for k in final])
def runs():
    for n in ('C15','C15B','C40','C40B','M64','R64','H4','H3','H1','H2'):
        if n.startswith('C'):
            d=w/n
            initial=d/'pilot.json'
            path=lambda k:d/'archive'/f'{800800+k}.json'
        else:
            d=h/n
            initial=d/json.loads((d/'cfg.json').read_bytes())['input']
            s=int((d/'start_sweep.txt').read_text())
            path=lambda k:d/'snapshots'/f'state_{s+k}.json.gz'
        a=get(initial)
        b=get(path(10000))
        c=get(path(150000))
        out={'start_to_150k':report(a,c),'10k_to_150k':report(b,c)}
        print(n,[(v['retained'],v['n0'],v['top10_retained'],v['top10_overlap'],v['endtop10_old'],v['max0_layer'],v['max1_layer']) for v in out.values()],flush=True)
        yield n,out
if __name__=='__main__':
    result=dict(runs())
    with (here/'memory_150k.json').open('x') as out:json.dump(result,out,indent=1)
