"""Transition reference independent of the production proposal. Counts rejections."""
import numpy as np, json,csv,math
from collections import Counter
from numba import njit
@njit
def draws(N,start,seed,off,to,accept):
    np.random.seed(seed);x=start;vis=np.zeros(len(off)-1)
    for j in range(-10000,N):
        k=np.random.randint(off[x],off[x+1])
        if np.random.random()<accept[k]:x=to[k]
        if j>=0:vis[x]+=1.
    return vis/N
def run():
    z=json.load(open('fixture.json'));s=z['states'];n=len(s)
    aut=np.array([x['aut'] for x in s]);N=np.array([x['N4'] for x in s]);v=np.array([x['N0'] for x in s])
    w=np.exp(np.array([x['lnW'] for x in s])-s[0]['lnW'])
    p=w/aut;p/=p.sum()
    m=np.zeros((n,n),int)
    for i,j,c in z['moves']:m[i,j]=c
    D=m.sum(1);q=m/D[:,None]
    off=np.r_[0,D.cumsum()]
    row,col=m.nonzero()
    to=np.repeat(col,m[row,col])
    ix=np.repeat(row,m[row,col])
    A=np.minimum(1.,w[to]*D[ix]/(w[ix]*D[to]))
    def matrix(a):
        P=np.zeros(q.shape);np.add.at(P,(ix,to),a/D[ix])
        P[np.diag_indices(n)]=1.-P.sum(1)
        return P
    H=matrix(A);flux=p[:,None]*H
    err=np.max(abs(flux-flux.T));drift=np.max(abs(p@H-p))
    assert min(H.ravel())>-1e-11 and max(err,drift)<1e-11
    B=matrix(np.minimum(1.,w[to]/w[ix]))
    wrong=D*p;wrong/=wrong.sum()
    assert np.max(abs(wrong@B-wrong))<1e-11
    tv=lambda a,b:float(.5*abs(a-b).sum())
    eq=lambda a:dict(seed=float(a[N==80].sum()),two=float(a[N==82].sum()),pair=float(a[(N==84)&(v==20)].sum()),split=float(a[v==21].sum()),split_at_84=float(a[v==21].sum()/a[N==84].sum()))
    summary=dict(flux=float(err),drift=float(drift),target=eq(p),naive=eq(wrong),naive_TV=tv(p,wrong),automorphisms=dict(Counter(map(int,aut))),edges=len(row)//2)
    observed={}
    for steps in [2000000,20000000,100000000]:
        errors=[]
        for start in [0,int(np.where(v==21)[0][0])]:
            x=draws(steps,start,33000+steps+start,off,to,A)
            errors.append(tv(x,p));observed[str(steps)+'_'+str(start)]=x
        summary[str(steps)]=errors
        if max(errors)<.02:break
    print(summary)
    with open('balance.json','x') as f:json.dump(summary,f,indent=2)
    with open('target.csv','x',newline='') as f:
        ww=csv.writer(f);ww.writerow(['id','N4','N0','Aut','proposals','exact','naive',*observed])
        for i in range(n):ww.writerow([i,N[i],v[i],aut[i],D[i],p[i],wrong[i],*(x[i] for x in observed.values())])
if __name__=='__main__':run()
