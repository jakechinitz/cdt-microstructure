from ring import *
import math,csv
from fractions import Fraction as F
def numbers(f):return [{k:int(v) for k,v in r.items()} for r in csv.DictReader(f.open())]
def check():
 print('sweep N4 peak legal full down up best_reduction expected_tag_delta_per_1000')
 for t in times:
    raw,A,d,S,D=load(t);x=max(D,key=D.get)
    f=home/str(t)
    for ext in ['csv','log']:assert (f/('testwhole10.'+ext)).read_bytes()==(f/('testsimple10.'+ext)).read_bytes()
    RR=list(rings(A,d,S));R=numbers(f/'testwhole10.csv')
    B=[]
    for r in R:
        z=RR[r['i']]
        assert z[:4]==tuple(r[j] for j in ['x','z','b','c'])
        m=r['m']
        assert m==len(z)-4 and d[z[:2]]==r['old']
        deg=D.copy()
        for j,u in enumerate(z[:4]):deg[u]+=m if j>1 else -m
        assert max(deg.values())==r['peak'] and deg[x]==r['tag']
        if deg[x]!=D[x]:assert r['full']
        B.append((deg[x]-D[x])*m)
    print(t,len(A),D[x],len(R),sum(r['full'] for r in R),sum(i<0 for i in B),sum(i>0 for i in B),D[x]-min(r['peak'] for r in R),round(sum(B)*1000/(45*len(A)),6))
 print('sweep move forward_count reverse_count MH_probability')
 for t in times[:2]:
    f=home/str(t)/'odds'
    for ext in ['csv','log']:assert (f/('oddswhole10.'+ext)).read_bytes()==(f/('oddssimple10.'+ext)).read_bytes()
    T=defaultdict(list)
    for l in (f/'oddswhole10.log').read_text().splitlines():
        if not l.startswith('path'):continue
        _,i,_,j,_,a,_,b=l.split();assert int(j)==len(T[int(i)])
        T[int(i)].append((int(a),int(b)))
    cases=list(csv.DictReader((f/'oddswhole10.csv').open()))
    for i,row in enumerate(cases):
        assert int(row['outcome'])==1 and float(row['deltaW'])==0
        u=[int(row[j]) for j in ['M','D','Z','P']]
        assert u[0]==len(cases) and len(T[i])==int(row['compensation'])
        assert 2*len(T[i])+6==int(row['f'])
        Q=math.prod(F(a,b) for a,b in T[i])*F(u[0]*u[1],u[2]*u[3])
        assert abs(math.log(float(Q))-float(row['logq']))<1.e-9
        print(t,i,T[i][0][0],T[i][0][1],'%.6g'%float(Q))
if __name__=='__main__':check()
