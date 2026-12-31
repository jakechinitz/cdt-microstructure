from random_start import *
from collections import Counter
import csv,io
folder=Path('C:/cdt_phase_test/ordinary3_Grown32k01/measurement')
def read(p):return json.loads(p.read_bytes())
def load(k,i):
    f=folder/('block_%08d'%k)
    m=read(f/'verified.json')
    j=m['items'][i];q=j['state']
    path=f/f'{i}.npz'
    assert m['epoch']==k and j['file']==path.name and q['id']==i and sha(path)==j['sha256']
    with np.load(path) as z:d=[z[r] for r in 'hvp']
    h,a,b=d
    assert h[0]==40 and len(a)==q['N0'] and len(b)==q['N4']
    assert len(set(a[:,0]))==len(a) and (np.bincount(a[:,1])==q['nv']).all()
    s=keys(d)
    assert (np.array(list(map(len,s)))*2==q['V']).all()
    count=np.bincount(b[:,1:6].ravel())
    busiest=set(a[np.lexsort((a[:,0],-count))[:30],0].tolist())
    return q,set(a[:,0].tolist()),busiest,s,j['sha256']
def study():
    out=[]
    for i in range(2):
        for k in range(100000,200000,10000):
            guard.gate()
            q,v,hot,s,origin=load(k,i)
            size=np.array(list(map(len,s)))
            top=size>=size.max()*.35
            for lag in [1000,2000]:
                _,w,_,u,dest=load(k+lag,i)
                rem=np.array([len(a&b) for a,b in zip(s,u)])
                lost=1-rem/size
                out.append(dict(parent=[312558,332639][i],sweep=k,lag=lag,n0=q['N0'],n41=q['N41'],n32=q['N32'],vfrac=q['N0']/q['N41'],other=q['N32']/q['N41'],vertex=1-len(v&w)/len(v),hot=1-len(hot&w)/len(hot),tet=1-rem.sum()/size.sum(),bulk=1-rem[top].sum()/size[top].sum(),passed=int(sum(lost>.9)),bulkpassed=int(sum(lost[top]>.9)),nhi=int(sum(top)),allbulk=bool(np.all(lost[top]>.9)),minbulk=min(lost[top]),minany=min(lost),source=origin,second=dest,each=lost))
    put(here0/'turnover.json',out)
    stream=io.StringIO()
    cols=list(out[0].keys())[:-1]
    w=csv.DictWriter(stream,fieldnames=cols,extrasaction='ignore',lineterminator='\n');w.writeheader();w.writerows(out)
    p=here0/'turnover.csv'
    if p.exists():assert stream.getvalue().encode()==p.read_bytes()
    else:
        with p.open('xb') as f:f.write(stream.getvalue().encode())
    for lag in [1000,2000]:
        r=[x for x in out if x['lag']==lag]
        print(lag,[(k,round(np.mean([x[k] for x in r]),5)) for k in ('vfrac','other','vertex','hot','tet','bulk','passed','minbulk','allbulk')],max(x['passed'] for x in r))
    print('peak',guard.mem())
if __name__=='__main__':
    job=guard.limit();study()
