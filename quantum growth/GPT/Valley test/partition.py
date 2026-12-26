"""Sum over fillings by eliminating binary simplex variables. Fixed candidate edges, measured boundary."""
from skeleton import *
import math
from itertools import combinations as comb
def weight(w,c):
    d=np.zeros((5,5))
    for i,j in comb(range(5),2):
        a,b=c[i],c[j]
        d[i,j]=d[j,i]=w.sp(a,b)+(w.tick[a]-w.tick[b])**2/9
    G=(d[0,1:,None]+d[0,None,1:]-d[1:,1:])/2
    B=np.r_[-np.ones((1,4)),np.eye(4)]
    U=B@np.linalg.inv(G)@B.T
    terms={};total=0
    for i,j in comb(range(5),2):
        a,b,e=[k for k in range(5) if k!=i and k!=j]
        x,y,z=d[a,b],d[b,e],d[a,e]
        area=.5*np.sqrt(x*y-((x+y-z)/2)**2)
        terms[(c[a],c[b],c[e])]=area
        total-=area*np.arccos(np.clip(-U[i,j]/np.sqrt(U[i,i]*U[j,j]),-1,1))
    return total,terms,np.sqrt(np.linalg.det(G))/24
def bits(names):
    return {x:np.arange(2).reshape((1,)*i+(2,)+(1,)*(len(names)-i-1)) for i,x in enumerate(names)}
def eliminate(F):
    # Identify Boolean variables joined by forced equalities or complements before summing.
    aliases={}
    def root(i):
        parity=0
        while i in aliases:
            i,bit=aliases[i];parity^=bit
        return i,parity
    for s,f in F:
        if len(s)!=2 or f.shape[-1]!=1:continue
        a,b=root(s[0]),root(s[1])
        if a[0]==b[0]:continue
        if np.array_equal(f[...,0],np.eye(2)):k=0
        elif np.array_equal(f[...,0],1-np.eye(2)):k=1
        else:continue
        aliases[b[0]]=(a[0],k^a[1]^b[1])
    new=[]
    for s,f in F:
        V=tuple(sorted(set(root(i)[0] for i in s)))
        labels=bits(V)
        ix=tuple(labels[root(i)[0]]^root(i)[1] for i in s)
        g=f[ix]
        if np.all(g==1):continue
        new.append((V,g))
    F=new;W=0
    while True:
        v=collections.defaultdict(set)
        for s,_ in F:
            for x in s:v[x].update(s)
        if not v:break
        key=min(v,key=lambda x:len(v[x]))
        scope=sorted(v[key]);W=max(W,len(scope))
        if W>20:raise RuntimeError(('width',W))
        val=1.;rest=[]
        for s,f in F:
            if key in s:val=val*f.reshape(tuple(2 if i in s else 1 for i in scope)+(-1,))
            else:rest.append((s,f))
        j=scope.index(key)
        rest.append((tuple(i for i in scope if i!=key),val.sum(axis=j)))
        F=rest
    return np.prod(np.array([np.atleast_1d(x) for _,x in F]),axis=0),W
params=np.array([[0,0],[.0459,0],[.0768,0],[.0459j,0],[.0768j,0],[.0459,.1],[.0459,.12],[.0459j,.1j]])
def calc(name):
    w,Q,ref=data(name)
    assert ref['disjoint_rings']==0
    C=candidates(w,Q)
    clauses,needed,fix,dead,U=wallfilter(w,Q,C)
    table=[];base=set(Q)
    for a,b in clauses:
        s=tuple(sorted((a|(b or set()))&U))
        if not s:continue
        X=bits(s)
        y=len(a&fix)+sum(X[i] for i in a&U)
        z=len(b&fix)+sum(X[i] for i in b&U) if b is not None else 1
        mask=(y==z)&(y<=1)
        table.append((s,mask[...,None]))
    for a in needed:
        if a&fix:continue
        s=tuple(sorted(a&U))
        table.append((s,(sum(bits(s).values())>0)[...,None]))
    fixed={h for i in fix for h in comb(C[i],3)}
    variable=collections.defaultdict(set)
    areas={}
    for i in sorted(U):
        action,terms,vol=weight(w,C[i])
        energy=params[:,0]*action-params[:,1]*vol
        table.append(((i,),np.exp(np.outer(np.array([0,1])-int(C[i] in base),energy))))
        for h,area in terms.items():
            if h not in fixed:variable[h].add(i);areas[h]=area
    bd=collections.Counter(f for p in Q for f in comb(p,4))
    outer={h for f,n in bd.items() if n==1 for h in comb(f,3)}
    for h,s in variable.items():
        if h in outer:continue
        s=tuple(sorted(s))
        x=(sum(bits(s).values())>0).astype(int)-int(any(C[i] in base for i in s))
        table.append((s,np.exp(x[...,None]*(2*np.pi*areas[h]*params[:,0]))))
    if U:y,width=eliminate(table)
    else:y,width=np.ones(len(params)),0
    z=dict(name=name,count=int(round(y[0].real)),width=width,C=ref['total'],V=ref['volume'])
    for i,v in enumerate(y):
        z['log'+str(i)]=np.log(abs(v))+np.real(params[i,0]*z['C']-params[i,1]*z['V'])
        z['coherence'+str(i)]=abs(v)/z['count']
    p=Path('sets')/(name+'.json')
    if p.exists():
        records=json.loads(p.read_text())['components']
        for j,(k,l) in enumerate(params):
            test=math.prod(sum(np.exp(k*o['dC']-l*o['dV']) for o in r['options']) for r in records)
            assert np.isclose(y[j],test,atol=1e-8,rtol=1e-9),(y[j],test)
    print(name,z['count'],width,round(z['log1'],6),flush=True)
    return z
if __name__=='__main__':
    with open(sys.argv[1]+'.csv','x',newline='') as f:
        for p in sorted(Path().glob('*_1.15*.json')):
            if p.name.startswith('1'):continue
            r=calc(p.stem)
            if f.tell()==0:
                wr=csv.DictWriter(f,fieldnames=list(r));wr.writeheader()
            wr.writerow(r);f.flush()
