from test import *
sys.path.insert(0,'../Counting control')
from evaluate import read,claude,save
from segment import mesh
from statistics import mean
from collections import defaultdict,Counter
def contact(p):
    K,W,L,S=mesh(p)
    space=[w for w in W if all(L[e]==0 for e in C(w,2))]
    def issues(k):
        link=defaultdict(list)
        for w in space:
            for f in C(w,k):
                link[f].append(set(w)-set(f))
        bad=[]
        for f,H in link.items():
            rem=H[:];n=0
            while rem:
                a=rem.pop();n+=1
                for step in range(len(H)):
                    s=len(a)
                    for u in rem[:]:
                        if a&u:a|=u;rem.remove(u)
                    if s==len(a):break
            if n!=1:bad.append((f,n))
        return bad
    return issues(1),issues(2)
def analyze(items,out):
    rows=[];report=[];paths=[]
    for name,p,on in items:
        g=list(csv.reader(open(name+'.geom')))
        assert len(g)==601 and all(int(t[7])==0 for t in g)
        h,c=read(name);rows+=h;path=Path(name+'_6000.txt');paths.append(path)
        m=inspect(path);check(path)
        assert m['many']==m['unused']==m['one']==0
        vv,ee=contact(path)
        times=list(csv.reader(open(name+'.times')))
        assert len(times)==600
        late=h[150:]
        r=dict(**c,necks=h[-1]['necks'],largest=h[-1]['largest'],maxstar=h[-1]['share'],**{k:m[k] for k in ['cells','spatial','two','paired_components','K12','K13','K22']},badvertices=str(vv),badedges=str(ee),accepted=h[-1]['accepted'],stopped=times[-1][6],escapes=times[-1][7],returns=times[-1][8],nonlayered=sum(bool(float(t['noninteger'])) for t in h),**{'late_'+k:mean(float(t[k]) for t in late) for k in ['largest','necks','distance','noninteger','N0','N4','share']},above=sum(t['largest']>=.5 for t in late))
        print(name,r['escapes'],r['returns'],len(vv),len(ee),r['accepted'],r['stopped'],r['above'],flush=True)
        report.append(r)
    claude(paths,rows[299::300],out+'cuts.txt')
    save(out+'.csv',report);save(out+'_points.csv',rows)
if __name__=='__main__':
    if 'joined' in sys.argv:analyze([('joined_'+s,-1,on) for on,s in enumerate(['off','on'])],'joined')
    else:analyze(names,'paired')
