from audit import *
from statistics import mean,median
sys.path[:0]=['../Paired faces','../Block size screen','../Contact bridge']
import read as prev
from scores import ess
from stats import rhat
import validate,evaluate
from collections import Counter,deque,defaultdict
from itertools import combinations as C
# Load the independent winding reconstruction supplied by Free shortest loop.
import independent
def crosscheck(mesh):
    adj=independent.adjacency(mesh)
    result=[]
    for x in sorted(adj):
        q=deque([(x,0,0)]);seen={(x,0)}
        while q:
            i,n,l=q.popleft()
            if i==x and abs(n)==1:result.append(l);break
            for j,z in adj[i]:
                if (j,n+z) not in seen:seen.add((j,n+z));q.append((j,n+z,l+1))
    return result
def trips(seq,lo,hi):
    s=[]
    for v in seq:
        x=-1 if v<=lo else (1 if v>=hi else 0)
        if x and (not s or x!=s[-1]):s.append(x)
    return max(0,len(s)-1)//2,max(0,len(s)-1)
def ecount(x):
    return float(ess(np.array(x))) if np.ptp(x)>1e-13 else 0.
def reweight(a):
    # Four restrained slots only, equal sample counts. Solve for free energy offsets.
    b=a[:,[0,1,3,4]].reshape(-1)
    boltz=np.exp(-np.array([[bias(j,x) for x in b] for j in [0,1,3,4]]))
    z=np.ones(4)
    for i in range(20000):
        w=1/(1/z@boltz)
        new=boltz@w;new/=new[0]
        if max(abs(new/z-1))<1e-12:break
        z=new
    else:raise ValueError('no overlap')
    w/=sum(w)
    return b@w,1/(w@w)
def diagnostics(n):
    f=rows(n,'frames');assert len(f)==1505
    X=np.array([float(x['A']) for x in f]).reshape(-1,5)
    W=np.array([int(x['walker']) for x in f]).reshape(-1,5)
    trip=[]
    for j in range(5):
        t=np.argmax(W==j,axis=1);a=X[np.arange(len(t)),t]
        st,leg=trips(t,0,4);gt,hops=trips(a,.2,.45)
        trip.append(dict(run=n,id=j,slot_trips=st,slot_legs=leg,shape_trips=gt,shape_legs=hops,min_A=a.min(),max_A=a.max(),free=sum(t[1:]==2),late_free=sum(t[151:]==2)))
    pairs=[];swap=rows(n,'swaps')
    for i in range(4):
        a=[int(u['take']) for u in swap if int(u['left'])==i]
        assert len(a)==150
        pairs.append(dict(run=n,pair=str(i)+'-'+str(i+1),tried=len(a),swaps=sum(a),rate=mean(a),late=mean(a[75:])))
    action=rows(n,'local');windows=[]
    for j in range(5):
        u=X[151:,j]
        windows.append(dict(run=n,slot=j,accept=mean(int(x['take']) for x in action if int(x['slot'])==j),A=mean(u),std=np.std(u),minA=min(u),maxA=max(u)))
    x=X[151:];m,k=reweight(x)
    b=x[:,2]
    return trip,pairs,windows,dict(run=n,mean_A=mean(b),biased_estimate=m,abs_gap=abs(mean(b)-m),weight_ess=k,early=mean(b[:75]),late=mean(b[75:]),late_visitors=sum(t['late_free']>0 for t in trip))
def measurements(n):
    d=rows(n,'csv');fr=rows(n,'frames')[2::5]
    lengths=[list(map(int,r)) for r in csv.reader(open(n+'.lengths'))]
    geo=list(csv.reader(open(n+'.geom')))
    assert len(d)==len(lengths)==len(fr)==len(geo)==301
    points=[];err=0.;checked=0
    for i,(m,x,l,g) in enumerate(zip(d,fr,lengths,geo)):
        N,v=int(m['N4']),int(m['N0'])
        assert int(g[7])==0 and i*10==int(g[0])==int(m['sweep'])==l[0]
        assert (N,v)==(int(x['m']),int(x['n'])) and l[1]==len(l)-2==v
        err=max(err,abs(float(g[2])-v*math.log(4)+.8*N+.02*(N-1024)**2))
        points.append(dict(run=n,sweep=i*10,A=float(x['A']),binPeak=max(int(x['b'+str(b)]) for b in range(10))/N,walker=int(x['walker']),contact=int(x['bad']),L=min(l[2:]),median=median(l[2:]),distance=float(m['distance']),share=float(m['share']),N0=v,N4=N))
    assert err<1e-6
    cuts=[]
    with open(n+'.bin','rb') as stream:
        for t in range(20,3001,20):
            step,N=struct.unpack('<ii',stream.read(8))
            assert step==t and N==points[t//10]['N4']
            mesh=list(struct.iter_unpack('<15h',stream.read(30*N)))
            if t==20 or t%200==0:
                assert crosscheck(mesh)==lengths[t//10][2:];checked+=len(lengths[t//10])-2
            cuts.append(dict(run=n,sweep=t,N4=N,**evaluate.measure(mesh)))
        assert not stream.read(1)
    p=Path(n+'_3000.txt')
    assert mesh==[tuple(map(int,t.split())) for t in p.read_text().splitlines()]
    c=independent.verify(p.stem);assert c['period']==points[-1]['L']
    w=prev.inspect(p);prev.check(p);assert w['many']==w['unused']==w['one']==0
    late=points[151:]
    sec=np.loadtxt(n+'.times',delimiter=',')[:,1]
    assert len(sec)==31
    r=dict(run=n,secs=sec[-1],latetime=sec[-1]-sec[15],angles_err=err,checked=checked,**{k:mean(x[k] for x in late) for k in ['A','binPeak','L','median','distance','share','N0','N4','contact']},layered=sum(1-t['contact'] for t in points[1:]),over10=sum(t['L']>=10 for t in points[1:]),lateLargest=mean(t['largest'] for t in cuts[75:]),finalLargest=cuts[-1]['largest'])
    print(n,'free',round(r['A'],4),'cuts',round(r['lateLargest'],4),flush=True)
    return points,cuts,r,p
def main():
    trips0,pairs,windows,estimate=map(list,zip(*map(diagnostics,names)))
    for fn,a in [('walkers',sum(trips0,[])),('swaps',sum(pairs,[])),('windows',sum(windows,[])),('reweighted',estimate)]:prev.save(fn+'.csv',a)
    series,cuts,measure,paths=map(list,zip(*map(measurements,names)))
    prev.claude(paths,[t[-1] for t in cuts],'cutcheck.txt')
    prev.save('summary.csv',measure);prev.save('free.csv',sum(series,[]));prev.save('necks.csv',sum(cuts,[]))
    score_saved(series,cuts,measure)
def score_saved(series,cuts,measure):
    def score(x,k,method,cost):
        es=[ecount(t) for t in x];r=rhat(x)
        print(k,method,round(r,3),round(min(es),1),flush=True)
        return dict(key=k,method=method,Rhat=r,minESS=min(es),medianESS=median(es),medianRate=median(np.array(es)/np.array(cost)),**dict(zip(names,es)))
    results=[]
    for k in ['A','binPeak','distance','share','N0','L','median','N4']:
        x=np.array([[t[k] for t in v[151:]] for v in series])
        results.append(score(x,k,'direct',[m['latetime'] for m in measure]))
    results.append(score(np.array([[t['largest'] for t in v[76:]] for v in cuts]),'largest','direct',[m['latetime'] for m in measure]))
    # Matched 100-sweep cadence comparison. Use even tails for split statistics.
    oldbins=[t for t in csv.DictReader(open(group/'bins.csv')) if t['model']=='grouped']
    for stop in [3000,6000]:
        P=[];sec=[]
        for n in names:
            P.append([float(t['amplitude']) for t in oldbins if t['run']==n and int(t['sweep'])<=stop][-((stop//400)*2):])
            tt=np.loadtxt(group/(n+'.times'),delimiter=',',max_rows=600)[:,1]
            sec.append(tt[stop//10-1]-tt[stop//10-len(P[-1])*10-1])
        results.append(score(np.array(P),'A','grouped'+str(stop),sec))
    results.append(score(np.array([[t['A'] for t in v[170::10]] for v in series]),'A','exchange3000',[np.loadtxt(n+'.times',delimiter=',')[-1,1]-np.loadtxt(n+'.times',delimiter=',')[16,1] for n in names]))
    prev.save('scores.csv',results)
if __name__=='__main__':
    if 'saved' in sys.argv:
        def series_of(fn,cols):
            obs=rows(fn,'csv')
            return [[{k:float(t[k]) for k in cols} for t in obs if t['run']==n] for n in names]
        score_saved(series_of('free',['A','binPeak','distance','share','N0','L','median','N4']),series_of('necks',['largest']),[dict(latetime=float(m['latetime'])) for m in rows('summary','csv')])
    else:main()
