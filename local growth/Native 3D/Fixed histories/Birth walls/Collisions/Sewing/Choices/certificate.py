"""Two six-tick edges, one birth-pair history. Certify a nonzero determinant for every allowable x."""
from edge import *
from mpmath import iv
iv.dps=35
def scaled(u,mode):
    # s is d Regge/dx times sqrt(x), v is d V4/dx times sqrt(x)*sqrt(D-x).
    # y = D - x, expressed without subtracting intervals at x = 8/3.
    x=8*u/3;A=(mode=='A')
    if A:
        y=8*(1-u)/3;K=iv.mpf(4)/9
        m=[1,4,5]
        c=[iv.mpf(1)/3,None,iv.mpf(1)/9]
        off=[0,x/6,0]
    else:
        y=4-x;K=iv.mpf(8)/27
        m=[3,4,5]
        c=[iv.mpf(2)/9,None,iv.mpf(2)/9]
        off=[0,x/18,0]
    s=iv.mpf(0)
    for i,(r,num) in enumerate(zip(m,[4,6,4])):
        a=iv.mpf(2*r*(6-r))/9
        H=a-x/4
        if c[i] is None:theta=iv.atan2(iv.sqrt(K*y*H),-off[i])
        else:theta=iv.atan2(iv.sqrt(K*H),c[i]*iv.sqrt(y))
        s+=(2*iv.pi*num-24*theta)*(2*a-x)/(4*iv.sqrt(4*a-x))
    return s,iv.sqrt(K)*(y-x)/2,iv.sqrt(y)
def bound(a,b):
    u=iv.mpf([a,b])
    sa,va,ya=scaled(u,'A')
    sb,vb,yb=scaled(u,'B')
    # multiply determinant by x sqrt(Da-x) sqrt(Db-x)
    return sa*vb*ya-sb*va*yb,sa
def check():
    stars=read('overlap')
    for i,mode,pat in [(24,'A',[1,4,5]),(23,'B',[3,4,5])]:
        g=stars[i]
        assert g['pat']==[[[0,*pat,6],24]]
        assert g['link']==[pat[0]]*4+[pat[1]]*6+[pat[2]]*4
        print(mode,pat,g['n'],'edges; scores:')
        for x in [0.1,4/9,1,4/3,2.5]:
            s,v=evaluate_edge(g,x)
            a,b,y=scaled(iv.mpf(x)*3/8,mode)
            assert abs(s*sqrt(x)-float(a.mid))<1e-11
            assert abs(v*sqrt(x)*float(y.mid)-float(b.mid))<1e-11
            print(x,float(s),float(v))
    pending=[(0.,1.)];done=[]
    while pending:
        a,b=pending.pop()
        r,s=bound(a,b)
        if r.b<0 and s.b<0:
            done.append((a,b,str(r),str(s),float(r.b),float(s.b)))
        else:
            assert b-a>1e-9
            m=(a+b)/2
            pending.extend([(m,b),(a,m)])
    assert sum(b-a for a,b,*_ in done)==1
    print('certified subintervals',len(done),'worst upper bounds',max(n[-2] for n in done),max(n[-1] for n in done))
    return done
if __name__=='__main__':
    done=check()
    with (here/datetime.now().strftime('bounds_%Y%m%d_%H%M%S.csv')).open('x',newline='') as f:
        w=csv.writer(f);w.writerow(['u_left','u_right','determinant_scaled','angular_A_scaled'])
        w.writerows(row[:4] for row in done)
