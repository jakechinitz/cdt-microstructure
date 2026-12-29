from run import odds
from loop import names,src,Path,sys,csv
import numpy as np,struct,math,importlib.util
from collections import Counter,deque,defaultdict
from itertools import combinations as C
from statistics import mean,median
sys.path[:0]=['../Paired faces','../Block size screen','../Contact bridge']
import read as prev
from degree import degree
from scores import ess
from stats import rhat
import validate,evaluate
def imported(p):
    spec=importlib.util.spec_from_file_location('eventlog',p)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    return m
logs=imported(src/'launch.py')
# Adapt independent checkers to an unconstrained length, with no output changes upstream.
def generate():
    s=(src/'recover.py').read_text().split('def recover(rows):')[1].split('    # Every nonzero loop')[0]
    code='def adjacency(rows):'+s+'    return A\n'
    v=Path(validate.__file__).read_text().split('def frames')[0].replace('assert best==10','assert best<15')
    p=Path('independent.py')
    if not p.exists():p.write_text(v+code)
    assert p.read_text()==v+code
generate()
from independent import adjacency,verify
evaluate.verify=verify
def all_lengths(data):
    A=adjacency(data)
    result=[]
    for x in sorted(A):
        q=deque([(x,0,0)]);seen={(x,0)}
        while q:
            i,n,l=q.popleft()
            if i==x and abs(n)==1:result.append(l);break
            for j,z in A[i]:
                if (j,n+z) not in seen:seen.add((j,n+z));q.append((j,n+z,l+1))
    return result
def lengths(name):
    result={}
    for r in csv.reader(open(name+'.lengths')):
        t,n,*d=map(int,r);assert n==len(d)
        result[t]=d
    return result
def verify_frame(name):
    a=lengths(name);count=vert=0
    with open(name+'.bin','rb') as f:
        for i in range(20,6001,20):
            k,n=struct.unpack('<ii',f.read(8));assert k==i
            data=list(struct.iter_unpack('<15h',f.read(30*n)))
            assert degree(data)==10,(name,i)
            if i%200==0 or i==20:
                assert a[k]==all_lengths(data),(name,i)
                count+=1;vert+=len(a[k])
        assert not f.read(1)
    print(name,300,count,vert,flush=True)
    return dict(run=name,frames=300,degree=10,checked=count,vertices=vert)
def review(name):
    h,c=prev.read(name);p=Path(name+'_6000.txt')
    m=prev.inspect(p);prev.check(p)
    assert m['many']==m['unused']==m['one']==0
    g=list(csv.reader(open(name+'.geom')));a=lengths(name)
    assert len(g)==len(a)==601 and all(int(t[7])==0 for t in g)
    assert c['period']==min(a[6000])
    times=list(csv.reader(open(name+'.times')))
    assert len(times)==602
    ev=logs.events(name,1);T=1024*6000
    single=len(ev)
    groups=odds(name)
    assert len(groups)==3000 and all(int(row['sw'])==2*i+2 and row['test']=='0' for i,row in enumerate(groups))
    for row in groups:
        if row['take']=='1':
            assert row['size']==row['done']
            ev.append(dict(sweep=row['sw'],index=1024,oldclass=row['old'],newclass=row['new']))
    ev.sort(key=lambda e:(int(e['sweep']),int(e['index'])))
    def active(t):return int(any(int(t[i]) for i in (8,9,11)))
    intervals=[];s=active(g[0]);now=0;cts=[0,0]
    for e in ev:
        at=(int(e['sweep'])-1)*1024+min(1024,int(e['index'])+1)
        assert s==int(e['oldclass'])
        if s!=int(e['newclass']):
            intervals.append((now,at,s));cts[s]+=1;now=at;s=1-s
    intervals.append((now,T,s))
    assert cts==list(map(int,times[-3][7:9]))
    assert sum(int(r[5]) for r in times[-2:])==single
    for i,t in enumerate(g):
        assert active(t)==next(b for l,z,b in intervals if l<=i*10240<z or (z==T==i*10240))
    for r in h:
        d=a[r['sweep']];assert len(d)==r['N0']
        r.update(L=min(d),median=median(d),meanL=mean(d),maxL=max(d),shortest=d.count(min(d))/len(d),sub10=sum(z<10 for z in d)/len(d),contact=active(g[r['sweep']//10]))
    late=h[150:];l=[min(d) for d in a.values()]
    active_time=sum((z-l)*b for l,z,b in intervals)/T
    r=dict(name=name,**{("end_"+k):v for k,v in c.items()},entries=cts[0],exits=cts[1],active=active_time,bridges=single,acceptedgroups=len(ev)-single,Lreturns=sum(x<10<=y for x,y in zip(l,l[1:])),Lup=sum(x<y for x,y in zip(l,l[1:])),Ldown=sum(x>y for x,y in zip(l,l[1:])),minL=min(l),maxObserved=max(l),endLargest=h[-1]['largest'],under50=sum(t['largest']<.5 for t in late),**{k:mean(float(t[k]) for t in late) for k in ['L','median','meanL','maxL','shortest','sub10','largest','anylargest','necks','noninteger','distance','N0','N4','share']})
    print(name,cts,Counter(l[301:]),r['Lreturns'],flush=True)
    return r,h,p
def compare():
    r,h,p=zip(*map(review,names))
    prev.claude(p,[t[-1] for t in h],'cuts.txt')
    score=[]
    for key in ['L','median','largest','distance','N0','share','sub10','anylargest','N4','noninteger']:
        x=np.array([[float(t[key]) for t in rows[150:]] for rows in h])
        e=[ess(t) if np.ptp(t)>0 else 0 for t in x]
        rh=rhat(x)
        score.append(dict(key=key,R=rh,min_ess=min(e),**dict(zip(names,e)),early=x[:,:75].mean(),late=x[:,75:].mean()))
        print(key,round(rh,3),round(min(e),2),flush=True)
    prev.save('summary.csv',list(r));prev.save('frames.csv',sum(h,[]));prev.save('scores.csv',score)
if __name__=='__main__':
    if 'check' in sys.argv:prev.save('audit.csv',[verify_frame(n) for n in names])
    else:compare()
