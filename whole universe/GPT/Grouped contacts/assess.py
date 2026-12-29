from run import *
from statistics import mean,median
def setup():
    s=(base/'review.py').read_text()
    s=s.replace('from loop import','from run import odds\nfrom loop import')
    s=s.replace('ev=logs.events(name,1);T=1024*6000','''ev=logs.events(name,1);T=1024*6000
    single=len(ev)
    groups=odds(name)
    assert len(groups)==3000 and all(int(row['sw'])==2*i+2 and row['test']=='0' for i,row in enumerate(groups))
    for row in groups:
        if row['take']=='1':
            assert row['size']==row['done']
            ev.append(dict(sweep=row['sw'],index=1024,oldclass=row['old'],newclass=row['new']))
    ev.sort(key=lambda e:(int(e['sweep']),int(e['index'])))''')
    s=s.replace('int(e[\'index\'])+1','min(1024,int(e[\'index\'])+1)').replace('times[-2:])==len(ev)','times[-2:])==single')
    s=s.replace('bridges=len(ev)','bridges=single,acceptedgroups=len(ev)-single')
    s=s.replace('if l<=i*10240<z or (z==T==i*10240)','if l<=i*10240<z or (z==T==i*10240)')
    put('new_review.py',s)
setup()
import new_review as rw
from scores import ess
import numpy as np
def costs():
    out=[];bt=[]
    for n in names:
        a=odds(n)
        for k in [2,3,4]:
            x=[t for t in a if int(t['size'])==k]
            y=[t for t in x if t['take']=='1']
            bt.append(dict(run=n,size=k,tries=len(x),complete=sum(t['done']==t['size'] for t in x),accept=len(y),changed=sum(t['diff']=='1' for t in y),weightchanges=sum(t['z']!='0' for t in y)))
        for model,d in [('original',base),('grouped',Path.cwd())]:
            t=list(csv.reader(open(d/(n+'.times'))))
            a1,b1=[float(t[i-1][1]) for i in [300,600]]
            q=[x for x in csv.DictReader(open(d/'frames.csv')) if x['run']==n and int(x['sweep'])>3000]
            assert len(q)==150
            for key in ['L','median','largest','distance','N0','share','N4','noninteger']:
                x=np.array([float(v[key]) for v in q]);e=ess(x) if np.ptp(x)>0 else 0.
                out.append(dict(run=n,model=model,key=key,value=mean(x),early=mean(x[:75]),late=mean(x[75:]),seconds=b1,late_seconds=b1-a1,ess=e,rate=e/(b1-a1)))
    rw.prev.save('group_counts.csv',bt);rw.prev.save('efficiency.csv',out)
    for key in ['L','median','largest','distance','N0','share']:
        print(key,[round(median(t['rate'] for t in out if t['key']==key and t['model']==b),3) for b in ['original','grouped']])
if __name__=='__main__':
    if 'check' in sys.argv:rw.prev.save('audit.csv',[rw.verify_frame(n) for n in names])
    else:rw.compare();costs()
