"""Estimates for histories with fluctuating budgets. For stepwise cell counts use the measured total."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np,csv
from analyze import summarize,score,rhat
from pathlib import Path
from collections import defaultdict
def compile(folder):
    groups=defaultdict(list)
    for f in sorted(Path(folder).glob('*.npz')):groups[f.name.rsplit('_',1)[0]].append(f)
    rows=[]
    for name,group in groups.items():
        if len(group)!=3:continue
        model,L,T=name.split('_');L=int(L);T=int(T)
        inputs=[np.load(f) for f in group]
        for key in ('volume','cells'):
            if key not in inputs[0]:continue
            y=np.vstack([r[key] for r in inputs]).astype(float)
            m=np.vstack([r['m'] for r in inputs])
            base=y.min()
            x=y-base+1
            a,obs=summarize(x)
            p=a.mean(0);w,e,g,n,cos,gauss=score(p)
            disp=np.linalg.norm(a.std(0))/np.linalg.norm(p)
            R=(p.max()/(2*np.pi**2))**(1/3)
            dt=1 if 'cells' not in inputs[0] else np.sqrt(9/(24*np.pi))
            act=np.vstack([r['energy'] for r in inputs])
            t=np.arange(T)-T//2;tot=np.concatenate([r['totals'] for r in inputs])
            predR=(3*dt*p.sum()/(8*np.pi**2))**.25
            pred=2*np.pi**2*predR**3*np.cos(np.minimum(abs(t)*dt/predR,np.pi*.5))**3
            fixed=np.linalg.norm(pred-p)/np.linalg.norm(p)
            ww=obs[:,0].reshape(3,-1);hh=obs[:,1].reshape(3,-1)
            target=4/3*L**4*dt
            if 'cells' in inputs[0]:target=round(4/3*L**4)
            else:target=inputs[0]['settings'][3]
            rows.append([folder,model,key,L,T,base,tot.mean(),tot.mean()/target,tot.std()/target,y.sum(1).mean(),len(y),ww.mean(),p.max(),obs[:,2].mean(),obs[:,3].mean(),rhat(ww),rhat(hh),rhat(act),w,e,g,n,disp,R/(w*dt) if key=='volume' else '',fixed if key=='volume' else '',np.ptp(ww.mean(1))/ww.mean(),np.ptp(hh.mean(1))/hh.mean(),m.max()])
            dest=Path(folder+'_analysis');dest.mkdir(exist_ok=True)
            np.savez_compressed(dest/(name+'_'+key+'.npz'),mean=p,sd=a.std(0),cos=cos,gauss=gauss,pred=pred,starts=a.reshape(3,-1,T).mean(1),raw=y[::50],cov=np.cov(a.T))
        for r in inputs:r.close()
    return rows
if __name__=='__main__':
    import sys
    with open(sys.argv[1],'x',newline='') as f:
        writer=csv.writer(f)
        writer.writerow('folder model key L T floor actual_budget budget_ratio budget_sd total n width height moment dominant w_rhat h_rhat energy_rhat cos_scale cos_error gaussian_error exponent relative_sd Rratio abs_error w_span h_span max_m'.split())
        for folder in sys.argv[2:]:
            rows=compile(folder)
            for name,key in sorted(set((r[1],r[2]) for r in rows)):
                mat=np.array([r for r in rows if r[1]==name and r[2]==key],dtype=object)
                if len(mat)>1:
                    slopes=np.polyfit(np.log(mat[:,6].astype(float)),np.log(mat[:,[11,12,22]].astype(float)),1)[0]
                    print(folder,name,key,'W H relSD',slopes.round(4),'worst R',round(mat[:,15:18].max(),4),'last errors',mat[-1,[19,20,24]])
                writer.writerows(mat)
