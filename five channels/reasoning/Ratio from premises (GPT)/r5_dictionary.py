from pathlib import Path
from itertools import combinations
import mpmath as mp
import json
home=Path(__file__).resolve().parent
mp.mp.dps=70
def put(p,text):
 if p.exists():assert p.read_text()==text
 else:
    with p.open('x') as h:h.write(text)
def simplex(k,r):
    a=(1+3*mp.mpf(r)**2)/4
    def d(i,j):return 0 if i==j else a if (i<k)!=(j<k) else 1
    G=mp.matrix(4)
    for i in range(4):
        for j in range(4):G[i,j]=(d(4,i)+d(4,j)-d(i,j))/mp.mpf(2)
    B=mp.matrix(5,4)
    for i in range(4):B[i,i]=1;B[4,i]=-1
    H=B*(G**-1)*B.T
    v=mp.sqrt(mp.det(G))/24
    z=0
    for i,j in combinations(range(5),2):
        u,w,y=sorted(set(range(5))-{i,j})
        x1,x2,x3=d(u,w),d(u,y),d(w,y)
        count=mp.sqrt((4*x1*x2-(x1+x2-x3)**2)/3)
        assert min(abs(count-1),abs(count-r))<mp.mpf('1e-60')
        t=mp.acos(-H[i,j]/mp.sqrt(H[i,i]*H[j,j]))
        z+=count*t/(2*mp.pi)
    assert abs(v*96-mp.sqrt(8*a-3 if k==1 else 12*a-7))<mp.mpf('1e-60')
    return z,v
def calc(r):
    s41,v41=simplex(1,r);s32,v32=simplex(2,r)
    A=mp.log(2)*(s41-1-r);B=mp.log(2)*(s32-2*r)
    delta=A-B;gamma=2*r*mp.log(2)
    return dict(alpha=mp.mpf(1+3*r*r)/4,angle41=s41,angle32=s32,v41=v41,v32=v32,gamma=gamma,k0=gamma-6*delta,Delta=delta,k4curv_paper=B-delta,k4curv_engine=B,G0_over_a2=mp.sqrt(3)/(16*mp.log(2)))
if __name__=='__main__':
 x,y=calc(3),calc(5)
 assert abs(x['k0']-mp.mpf('2.20205311516'))<mp.mpf('5e-12') and abs(x['Delta']-mp.mpf('.326138328034'))<mp.mpf('5e-13')
 out={str(r):{k:mp.nstr(v,48) for k,v in calc(r).items()} for r in (1,3,5)}
 put(home/'r5_numbers.json',json.dumps(out,indent=1))
 for k in y:print(k,mp.nstr(y[k],21))
 print('vertex odds x',mp.exp(y['gamma']-x['gamma']))
 print('matched 2-8 k4 start',mp.nstr(mp.mpf('.923')+(y['k0']-x['k0'])/6,21))
 print('relative volume',*[mp.nstr(y[k]/x[k],10) for k in ('v41','v32')])
