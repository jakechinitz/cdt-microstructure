from independent import *
from analysis_fixed import measure,save,names
from validate import verify
from clock_section import solve
import numpy as np
def assess(t,n,r):
    label=f'{t}_{n}_{r}'
    a,b=measure(t,n,r)
    for fname,rows in [('av'+label+'.csv',a),('mix'+label+'.csv',[b])]:
        if not Path(fname).exists():save(fname,rows)
        else:assert list(csv.DictReader(open(fname)))==[{k:str(v) for k,v in row.items()} for row in rows]
    ck=[];vr=[];m=[]
    for s in names:
        root=f'u{t}_{s}_{n}_{r}'
        if r==0:
            old=Path('../Fixed time geometry')/f'u{t}_{s}_6000_0_0.txt'
            if n>6000:assert Path(root+'.csv').read_bytes().startswith(Path(f'u{t}_{s}_6000_0.csv').read_bytes())
            assert old.read_bytes()==Path(root+'_0.txt').read_bytes()
        m.append(np.loadtxt(root+'.moves',delimiter=',',dtype=int))
        for i in (n//2,n):
            stem=root+'_'+str(i)
            vr.append(verify(stem));ck.append(solve(stem))
    print(np.sum(m,axis=0))
    save('audit'+label+'.csv',vr);save('clock'+label+'.csv',ck)
if __name__=='__main__':assess(*map(int,sys.argv[1:]))
