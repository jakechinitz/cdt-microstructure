# Exploratory. Integrate the existing dual crossings mod D, no spatial slice input.
from assess import *
from collections import Counter
import inspect,degree,struct
f=inspect.getsource(degree.degree).replace('def degree','def bins').replace('    return p','''    assert p==10
    v=Counter(t%p for t in h.values())
    assert len(v)==p
    return np.array([v[j] for j in range(p)])''')
env=dict(vars(degree),np=np);exec(f,env);bins=env['bins']
def main():
    rows=[];out=[]
    for model,d in [('original',base),('grouped',Path.cwd())]:
        vals=[]
        for n in names:
            x=[]
            with open(d/(n+'.bin'),'rb') as file:
                for i in range(20,6001,20):
                    sw,N=struct.unpack('<ii',file.read(8));assert sw==i
                    data=list(struct.iter_unpack('<15h',file.read(30*N)))
                    if sw%100:continue
                    counts=bins(data)
                    r=counts/N;assert counts.sum()==N
                    a=abs(np.fft.rfft(r)[1])
                    x.append([a,r.max(),np.std(r)*10])
                    rows.append(dict(model=model,run=n,sweep=sw,amplitude=a,peak=r.max(),cv=np.std(r)*10,**dict(zip(['v'+str(i) for i in range(10)],counts))))
            vals.append(x[30:])
        for j,k in enumerate(['first harmonic','largest bin','CV']):
            a=np.array(vals)[:,:,j]
            m=list(a.mean(axis=1))
            out.append(dict(model=model,metric=k,R=rw.rhat(a),**dict(zip(names,m))))
            print(model,k,round(rw.rhat(a),3),[round(float(t),3) for t in m],flush=True)
    rw.prev.save('bins.csv',rows);rw.prev.save('wall_summary.csv',out)
if __name__=='__main__':main()
