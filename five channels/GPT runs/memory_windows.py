import json,sys,statistics as stat
from pathlib import Path
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path('../Main continuation/Twenty').resolve()))


sys.path.insert(0,'C:/cdt_phase_test/anchor_128k_2026-12-17/tools')
import read_71_a4_revised as rev
data=Path('C:/cdt_phase_test/r5_200k_2026-12-27')
def rows(p):return [json.loads(l) for l in p.read_bytes().splitlines() if l.endswith(b'}')]

import ctypes
ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
here=Path(__file__).resolve().parent
h=data.parent/'large_volume_2026-12-08/runs'
def read(n):
    if n.startswith('C'):return rows(here/(n+'_metrics.jsonl'))
    x=rows(h/n/'op2_log.jsonl')
    z=int((h/n/'start_sweep.txt').read_text())
    for v in x:v['since']=v['sweep']-z
    return x
def measure(x,a,b,stride=1):
    r=[v for v in x if a<v['since']<=b and v['since']%stride==0]
    if not r:return None
    m=rev.protect(rev.a.local(r,(a+b)//2))
    m['f']=stat.mean(v['f'] for v in r)
    m['s']=a
    m['t']=b
    m['stride']=stride
    return m
if __name__=='__main__':
    table={}
    for n in ('C15','C15B','C40','C40B','M64','R64','H4','H3','H1','H2'):
        x=read(n)
        spans=[(0,150000,5000),(0,150000,1),(50000,150000,1)]
        spans.extend((i,i+50000,1) for i in range(0,min(300000,x[-1]['since']//50000*50000),50000))
        if not n.startswith('C'):
            spans.append((100000,300000,1))
            if n.startswith('H'):spans.append((350000,550000,1))
        table[n]=[measure(x,*span) for span in spans]
        print(n,' '.join(f"{m['L']:.3f}@{m['at']}[{m['U']:.2f}]" for m in table[n]))
    with (here/'memory_windows.json').open('x') as f:json.dump(table,f,indent=1)
