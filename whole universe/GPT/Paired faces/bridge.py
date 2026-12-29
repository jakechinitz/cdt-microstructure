"""Two legal settings for the same local patch. No changes to the sampler."""
from read import *
def make(collapsed):
    stem='witness'+str(collapsed)+'_0'
    relabel=[1,4,2,3,0] # (0 1 4) on the closing seam
    rows=[];winds=[]
    for t in range(10):
        for tet in C(range(5),4):
            for i in range(4):
                a=[5*t+k for k in tet[:i+1]]+[(5*(t+1)+k if t<9 else relabel[k]) for k in tet[i:]]
                z=[int(t==9 and v<5) for v in a]
                q=[4 if v==9 and collapsed else v for v in a]
                if len(set(q))<5:continue
                s=[int(j<=i<k and not(collapsed and t==0 and (q[j]==4 or q[k]==4))) for j,k in C(range(5),2)]
                rows.append(q+s);winds.append(z[1:])
    for suf,x in [('txt',rows),('wind',winds)]:
        with open(stem+'.'+suf,'x') as f:
            for row in x:print(*row,file=f)
    d=Counter(i for r in rows for i in r[:5])
    with open(stem[:-2]+'.csv','x') as f:
        print('sweep,N4,N0,peak',file=f);print(0,len(rows),len(d),max(d.values()),sep=',',file=f)
    a=verify(stem)
    p=Path(stem+'.txt');m=inspect(p);check(p)
    assert m['many']==m['one']==m['unused']==0
    vv,ee=contact(p);assert len(vv)==collapsed and not ee
    print(a,m['K13'],m['K22'],m['cells'],vv)
    return rows
def boundary(rows,points):
    B=Counter();Z={}
    for a in rows:
        p=a[:5]
        if not points.intersection(p):continue
        L={tuple(sorted((i,j))):v if i<j else -v for (i,j),v in zip(C(p,2),a[5:])}
        for t in C(sorted(p),4):
            B[t]+=1;Z[t]=tuple(L[e] for e in C(t,2))
    return {t:Z[t] for t in B if B[t]==1}
if __name__=='__main__':
    a=make(0);b=make(1)
    f=boundary(a,{4,9});g=boundary(b,{4})
    assert f==g and len(f)>0
    assert [r for r in a if not {4,9}.intersection(r[:5])]==[r for r in b if 4 not in r[:5]]
    print('common signed boundary',len(f))
