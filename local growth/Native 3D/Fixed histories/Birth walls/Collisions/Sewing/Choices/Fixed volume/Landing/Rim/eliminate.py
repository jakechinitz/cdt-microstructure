"""Use actual free/fixed masks for the 20 metric forms. Only equality of missing
edge values within a specified class is assumed. Avoid reliance on floating fits."""
from rank import *
def systems(n=5):
    g=gather(n);s=resolve(g)[0];q=label(g,s);E=g['pi'];T=g['T']
    w,keys,cnt=setup()
    keys=set(tuple(row) for row in keys)
    masks=set()
    for row in E:
        f=tuple(q[row])
        if f in keys:
            m=tuple(int(y) for y in T[row])
            k=tuple(int(y<0) for y in g['unit'][row])
            masks.add((f,m,k))
    variables={v:sp.Symbol('q'+str(round(v*12))) for f,m,k in masks for v,b in zip(f,k) if b}
    P=sp.Matrix(D.astype(int));polys=[];dat=[]
    for f,m,k in sorted(masks):
        M=sp.zeros(5)
        for h,(a,b) in enumerate(ij):
            M[a,b]=M[b,a]=variables[f[h]] if k[h] else int(f[h])-m[h]**2
        H=-P*M*P.T
        pol=sp.factor(H.det(method='domain-ge'))
        dat.append(dict(nineQ=f,ticks=m,free=k,det=str(pol)))
        if pol!=0 and pol not in polys:polys.append(pol)
    return variables,polys,dat
def run():
    v,P,dat=systems()
    print(len(dat),len(P),v,flush=True)
    out=[]
    for key in [None]+sorted(t for t in v if t==int(t)):
        subs={u:int(t)-next(m**2 for row in dat for f,m,k in zip(row['nineQ'],row['ticks'],row['free']) if f==t and k) for t,u in v.items() if t!=key and t==int(t)}
        eq=[f.subs(subs) for f in P]
        x=sorted(set(v.values())-set(subs),key=str)
        G=sp.groebner(eq,*x,order='grevlex')
        out.append(dict(extra=key,ideal=[str(g) for g in G]))
        print(key,len(G),[str(g) for g in G][-4:],flush=True)
    with (here/datetime.now().strftime('elimination_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(dict(forms=dat,tests=out),f,indent=1)
if __name__=='__main__':run()
