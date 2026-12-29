import sys,csv,math,struct,importlib.util
from statistics import mean
from pathlib import Path
from degree import degree,filedegree
sys.path.insert(0,'../Paired faces')
import read as prev
spec=importlib.util.spec_from_file_location('newrun','launch.py')
launch=importlib.util.module_from_spec(spec);spec.loader.exec_module(launch)
names=['s_'+s+'_'+a for a in ['on','off'] for s in ['thin','spread','joined']]+[f'm{i}_{s}_on' for i in range(2) for s in ['plain','touch']]
def one(name):
    g=list(csv.reader(open(name+'.geom')))
    assert len(g)==601 and all(int(t[7])==0 for t in g)
    h,c=prev.read(name)
    path=Path(name+'_6000.txt')
    m=prev.inspect(path);prev.check(path)
    assert m['many']==m['unused']==m['one']==0
    vv,ee=prev.contact(path)
    times=list(csv.reader(open(name+'.times')))
    assert len(times)==602
    logs=launch.events(name,int(name.endswith('_on')))
    late=h[150:]
    def contact(t):return int(any(int(t[i]) for i in [8,9,11]))
    S=contact(g[0]);T=1024*6000;now=0;L=[];cts=[0,0]
    for e in logs:
        pos=(int(e['sweep'])-1)*1024+int(e['index'])+1
        assert S==int(e['oldclass'])
        if S!=int(e['newclass']):
            L.append((now,pos,S));cts[S]+=1;now=pos;S=1-S
    L.append((now,T,S))
    assert cts==list(map(int,times[-3][7:9])),(name,cts,times[-3])
    assert sum(int(r[5]) for r in times[-2:])==len(logs)
    for i,t in enumerate(g):
        assert contact(t)==next(b for a,z,b in L if a<=i*10240<z or (z==T==i*10240))
    def live(lo):
        return sum(max(0,z-max(lo,a)) for a,z,b in L if b)/(T-lo)
    D=filedegree(name+'_0.txt')
    assert D==filedegree(path)
    r=dict(name=name,degree=D,joins=cts[0],resolutions=cts[1],moves=len(logs),active=live(0),late_active=live(T//2),longest=max([(z-a)/1024 for a,z,b in L if b] or [0]),necks=h[-1]['necks'],largest=h[-1]['largest'],maxstar=h[-1]['share'],**{k:m[k] for k in ['cells','spatial','two','paired_components','K12','K13','K22']},badvertices=str(vv),badedges=str(ee),accepted=h[-1]['accepted'],stopped=times[-3][6],**{'late_'+k:mean(float(t[k]) for t in late) for k in ['largest','necks','distance','noninteger','N0','N4','share']},above=sum(t['largest']>=.5 for t in late),**c)
    print(name,D,cts,live(0),flush=True)
    return r,h,path,[dict(name=name,start=a/1024,end=z/1024,contact=b) for a,z,b in L]
def all_degrees(name):
    D=filedegree(name+'_0.txt')
    with open(name+'.bin','rb') as f:
        for i in range(20,6001,20):
            sw,n=struct.unpack('<ii',f.read(8))
            assert sw==i and degree(list(struct.iter_unpack('<15h',f.read(30*n))))==D,(name,i)
    print(name,300,D,flush=True)
if __name__=='__main__':
    if 'degree' in sys.argv:
        for n in names:all_degrees(n)
    else:
        r,h,p,L=zip(*map(one,names))
        prev.claude(p,[t[-1] for t in h],'cuts.txt')
        prev.save('report.csv',list(r));prev.save('points.csv',sum(h,[]));prev.save('intervals.csv',sum(L,[]))
