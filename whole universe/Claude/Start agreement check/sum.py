import csv,numpy as np,sys,collections
def rd(f):return np.array([list(map(float,x)) for x in list(csv.reader(open(f)))[1:]])
G='../Free shortest loop/'
def act(x):
    x=x-x.mean();n=len(x);v=x@x/n;t=1
    for k in range(1,n//2):
        r=(x[:-k]@x[k:])/n/v
        if r<0.05:break
        t+=2*r
    return t
def rh(X):
    m=min(map(len,X));Y=[h for x in X for h in (x[:m//2],x[m-m//2:])];n=m//2
    return (((n-1)/n*np.mean([y.var(ddof=1) for y in Y])+np.var([y.mean() for y in Y],ddof=1))/np.mean([y.var(ddof=1) for y in Y]))**.5
cols=[(5,'busiest %',100),(8,'distance',1),(9,'unsliced %',100),(2,'points',1)]
for tag,names in [('1024 GPT',[G+x+'_on' for x in('thin','spread','contactA','contactB')]),('512 mine',['thin','spread','cA','cB'])]:
    A=[rd(n+'.csv') for n in names];print(tag,'(means over second half, settling time in sweeps)')
    for c,l,s in cols:
        X=[a[len(a)//2:,c]*s for a in A];st=[a[2,0]-a[1,0] for a in A]
        m=[x.mean() for x in X];w=max(abs(m[0]-m[1]),abs(m[2]-m[3]));b=abs((m[0]+m[1]-m[2]-m[3])/2)
        print('  %-11s'%l,' '.join('%6.2f'%x for x in m),'| gap between classes %.2f, within class %.2f | settling'%(b,w),' '.join('%.0f'%(act(x)*k) for x,k in zip(X,st)),'| Rhat %.2f'%rh(X))
for n in ['thin','spread','cA','cB','d5a','d5b']:
    E=[l.split(',') for l in open(n+'.events')][1:]
    ret=sum(int(e[11])==1 and int(e[12])==0 for e in E);a=rd(n+'.csv');h=a[len(a)//2:,9]
    print(n,'returns to fully layered',ret,'| late share of time layered %.1f%%'%(100*(h==0).mean()),'| unsliced %.1f%%'%(100*h.mean()))
