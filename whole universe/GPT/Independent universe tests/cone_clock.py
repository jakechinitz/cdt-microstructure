"""One-winding clock search. Only accept an independently checked timelike gradient.
Keep topology fixed. Maximize a common cone margin by separation, with no data fit.
"""
from intrinsic import *
from scipy.optimize import linprog
def clock(K,T,tol=2e-7,limit=60):
    u,h,d=winding(K,T)
    # If increments of the oriented graph are already closed, use them directly.
    period=sum(h[e]*a for e,a in d.items())
    S=sorted(K);V=sorted(u);iv={i:j for j,i in enumerate(V)}
    E=sorted(h);idx={e:i for i,e in enumerate(E)}
    B=np.zeros((len(E),len(V)-1))
    for i,j in E:
        if iv[i]:B[idx[i,j],iv[i]-1]=-1
        if iv[j]:B[idx[i,j],iv[j]-1]=1
    jump=np.rint(np.array([h[i,j]-u[j]+u[i] for i,j in E]))
    orient=np.array([d.get(e,0) for e in E],float)
    phi=np.linalg.lstsq(np.c_[B,jump],orient,rcond=None)[0]
    if phi[-1]>1e-9 and np.max(abs(np.c_[B,jump]@phi-orient))<1e-8:
        c=phi[:-1]/phi[-1]
        return 'integer',dict(zip(V,np.r_[0.,c])),dict(zip(E,orient/phi[-1])),d,0
    # For each unit future edge a in simplex coordinates and covector g:
    # h(a)-sqrt(g^T(G^-1+aa^T)g) > 0 is equivalent to a future clock.
    inds=[];vector=[];M=[]
    I=np.vstack((np.zeros(4),np.eye(4)))
    for s in S:
        D=np.zeros((5,5))
        for l,r in C(range(5),2):D[l,r]=D[r,l]=-1 if (s[l],s[r]) in T else 1
        H=np.linalg.inv((D[0,1:,None]+D[0,None,1:]-D[1:,1:])/2)
        for l,r in C(range(5),2):
            if (s[l],s[r]) not in T:continue
            a=d[s[l],s[r]]*(I[r]-I[l])
            vector.append(a);M.append(H+np.outer(a,a))
            inds.append([idx[s[0],v] for v in s[1:]])
    M=np.array(M);a=np.array(vector);I=np.array(inds)
    R=orient!=0
    A=np.c_[-B[R]*orient[R,None],np.ones(R.sum())]
    b=jump[R]*orient[R];best=-np.inf;candidate=None
    for it in range(1,limit+1):
        z=linprog(np.r_[np.zeros(B.shape[1]),-1.],A_ub=A,b_ub=b,bounds=(None,None),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        if not z.success:break
        c=z.x[:-1];upper=z.x[-1]
        y=B@c+jump;g=y[I]
        mg=np.einsum('ijk,ik->ij',M,g)
        length=np.sqrt(np.maximum(0,(mg*g).sum(1)))
        margin=(a*g).sum(1)-length
        if min(margin)>best:best=float(min(margin));candidate=(c,y)
        if upper-best<=tol or upper<=tol:break
        bad=(margin<upper-tol)&(length>1e-10)
        if not bad.any():break
        sep=mg[bad]/length[bad,None]-a[bad]
        rows=np.einsum('ij,ijk->ik',sep,B[I[bad]])
        A=np.vstack([A,np.c_[rows,np.ones(len(rows))]])
        b=np.r_[b,-(sep*jump[I[bad]]).sum(1)]
    if best<=tol:return 'unresolved',None,None,d,it
    c,y=candidate
    h=dict(zip(E,y));u=dict(zip(V,np.r_[0.,c]))
    assert max(abs(h[i,j]+h[j,k]-h[i,k]) for i,j,k in facets(K,3))<1e-7
    assert min(h[e]*s for e,s in d.items())>0
    return 'cone',u,h,d,it

def trial(K,T):
    label,u,h,d,it=clock(K,T)
    base=dict(method=label,iterations=it,valid=False,area_cv=None,lapse_cv=None,period_mean_lapse=None,rate_ratio=None)
    if u is None:return base,None
    info,profile=assess(K,T,u,h,d)
    if not info['clock_ok']:return base,None
    r=np.sqrt(-metric_data(K,T,h)[2])
    base.update(valid=True,area_cv=info['area_cv'],lapse_cv=info['lapse_cv'],period_mean_lapse=info['period_mean_lapse'],rate_ratio=float(max(r)/min(r)))
    return base,profile
if __name__=='__main__':
    with open('cone.csv','x',newline='') as out,open('cone_profiles.jsonl','x') as pp:
        for nt in [4,7]:
            for mode in ['one','spread']:
                K,T=seed(nt);ab=[(5*t+i,5*((t+1)%nt)+i) for t in range(nt) for i in (0,4)]
                for j in range(33):
                    if j in [0,1,2,4,8,16,32]:
                        z,p=trial(K,T);rec=dict(nt=nt,mode=mode,steps=j,**z)
                        if not out.tell():wr=csv.DictWriter(out,fieldnames=rec);wr.writeheader()
                        wr.writerow(rec);out.flush()
                        if p:pp.write(json.dumps(dict(**rec,**p))+'\n');pp.flush()
                        print(nt,mode,j,z['method'],z['iterations'],z['area_cv'],z['rate_ratio'],flush=True)
                    if j==32:break
                    i=0 if mode=='one' else j%len(ab)
                    a,b=ab[i];K,T,m=refine(K,T,tuple(sorted((a,b))));ab[i]=(m,b)
