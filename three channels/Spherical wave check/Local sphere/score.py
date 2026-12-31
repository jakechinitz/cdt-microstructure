from pathlib import Path
import os,hashlib,sys,json
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
work=Path(__file__).resolve().parent
times=[110000,140000,170000,200000]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(f):return json.loads(f.read_bytes())
def obtain(a):
    data=read(a/'anonymous.json')
    assert data['script']==sha(work/'reader.py') and data['inputs']==sha(a/'inputs.json')
    rec=data['output'];key=read(a/'key.json')
    assert key['plan']==sha(work/'PLAN.md')
    c=np.cos(np.arange(-3,3)*np.pi/3);s=np.sin(np.arange(-3,3)*np.pi/3)
    norm=np.array(rec['ref.npz']['P'])[:,:,-1:]
    def calc(t):
        ports=np.array(t['P'])/norm
        out={'FEM':c@ports[:,0]/3,'graph':c@ports[:,1]/3}
        B=np.array([[k['B'] for k in row] for row in t['B']])
        for tag,x,q in [('odd',(B[0]-B[1])/2,c),('even',(B[0]+B[1])/2,s)]:
            for j,n in enumerate(('B','unit')):
                y=q@x[:,j]/3
                out[n+'_'+tag]=np.array([y[2],-y[0],y[1],y[3],y[4]])
        return out
    cases={tuple(key['labels'][j]):calc(rec[f'v{j:02}.npz']) for j in range(16)}
    row={}
    for kind in ('space','time'):
        for d in cases[(kind,'plus',1)]:
            r=np.stack([(cases[(kind,m,1)][d]-cases[(kind,m,-1)][d])/2 for m in ('plus','cross','trace','sham')])
            row[kind+'_'+d]=r
    return {key:-x for key,x in row.items()}  # physical maximizing orientation, see CONVENTION.md
def summarize(X):
    res={}
    for key in X[0]:
        T=np.stack([r[key] for r in X])
        G=T[:2,:2,:2].mean(0).diagonal()
        vals=[]
        for i in (0,1):
            A=T[2:,i,i]*np.sign(G[i])
            net=A.mean()
            leakage=np.array([abs(T[2:,i,1-i]).mean(),abs(T[2:,2,i]).mean(),abs(T[2:,3,i]).mean()])
            vals.append(dict(positive=int(sum(A>0)),gain=G[i],ratio=A/abs(G[i]),net=net,
                             leak=leakage/net if net>0 else None,
                             passes=bool(sum(A>0)>=5 and all(3*leakage<net) and (G[i]>0 or 'FEM' not in key and 'graph' not in key))))
        res[key]=dict(detail=vals,raw=T)
    return res
def display(X):
    def short(x):return np.round(x,4)
    for k,v in X.items():
        print(k)
        for d in v['detail']:
            print('  ',d['passes'],'gain %.4g'%d['gain'],'signs',d['positive'],'amp',short(d['ratio']),'leak',short(d['leak']) if d['leak'] is not None else '-')
if __name__=='__main__':
    dirs=[work/f'copy_{i}_{k}' for k in times for i in (0,1)]
    v=[obtain(a) for a in dirs if (a/'anonymous.json').exists()]
    print('available',len(v))
    if len(v)==8:
        out=summarize(v);display(out)
        meta={p.name:sha(p) for p in work.iterdir() if p.is_file() and p.suffix in ('.md','.py') and p.name not in ('REPORT.md','display.py')}
        file_scores=summarize([{key:-x for key,x in t.items()} for t in v])
        r=json.dumps(dict(results=out,file_labels=file_scores,methods=meta),indent=1,default=lambda x:x.tolist(),allow_nan=False)+'\n'
        p=work/'scores.json'
        if p.exists():assert p.read_bytes()==r.encode()
        else:
            with p.open('xb') as f:f.write(r.encode())
    else:
        for a in v[:2]:
            for key in ['time_FEM','time_graph','space_B_odd','space_B_even']:
                print(key,np.round(1e5*a[key][:,:2],3))
