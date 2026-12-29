from scores import *
sys.path.insert(0,'../Fixed time geometry')
from analysis_fixed import rhat
from validate import verify
keys=['N4','N0','density','share','distance','noninteger']
def stems(t):return [f'u{t}_thin',f'u{t}_spread']
def paired(t):
    traces=[load(s) for s in stems(t)]
    n=min(len(x)-1 for x,z in traces)//4*4
    return n,np.array([x[1+n//2:1+n] for x,z in traces]),traces
def analyze():
    means=[];rh=[];checks=[]
    for t in (512,1024,2048):
        n,u,traces=paired(t)
        z=dict(target=t,sweeps=n*10,**{k:rhat(u[k]) for k in keys})
        print('Rhat',t,*(round(float(z[k]),3) for k in keys),flush=True)
        rh.append(z)
        for i,stem in enumerate(stems(t)):
            row=dict(stem=stem,target=t,sweeps=n*10,last=int(traces[i][0][-1]['sweep']))
            for k in keys:
                x=u[i][k];h=len(x)//2
                row[k]=x.mean();row[k+'_ess']=ess(x);row[k+'_drift']=x[h:].mean()-x[:h].mean()
                row[k+'_se']=x.std(ddof=1)/np.sqrt(ess(x)) if ess(x)>0 else None
            means.append(row)
            print(stem,n*10,*(round(row[k],4) for k in keys),'counts',*(round(row[k+'_ess'],1) for k in keys),flush=True)
    save('means.csv',means);save('rhat.csv',rh)
    for r in means:
        s=r['stem']+'_'+str(r['last'])
        checks.append(verify(s));print('verified',s,flush=True)
    save('legality.csv',checks)
if __name__=='__main__':analyze()
