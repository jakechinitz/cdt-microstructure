from extract import *
from math import sqrt,pi,acos
here=Path(__file__).resolve().parent
data=sorted(here.parent.glob('data_*/one.json'))[-1].parent
def read(name):return json.loads((data/(name+'.json')).read_text())['stars']
def q(i):return i*(6-i)*2/9
def geom(h,x):
    L=np.array([[q(abs(i-j)) for i in h] for j in h])
    L[0,4]=L[4,0]=x
    G=(L[0,1:]+L[1:,0,None]-L[1:,1:])/2
    H=np.linalg.inv(G)
    V=sqrt(np.linalg.det(G))/24
    dV=V*(H[:,3].sum())/2
    angles=[]
    for i,j in ((1,2),(0,2),(0,1)):angles.append(acos(-H[i,j]/sqrt(H[i,i]*H[j,j])))
    return V,dV,angles
def evaluate_edge(g,x):
    assert g['maxspan']==6
    D=Counter({i:2*pi*c for i,c in Counter(g['link']).items()})
    S=V=0.
    for h,c in g['pat']:
        v,dv,a=geom(h,x)
        V+=c*dv
        for i,y in zip(h[1:4],a):D[i]-=c*y
    for i,z in D.items():
        a=q(i);S+=z*(2*a-x)/(4*sqrt(x*(4*a-x)))
    return S,V
if __name__=='__main__':
    from scipy.optimize import brentq
    for name in ['one','near','overlap']:
        cases=read(name)
        for i,g in enumerate(cases):
            if g['maxspan']>6:continue
            f=lambda x:evaluate_edge(g,x)[0]
            grid=np.linspace(.001,8/3-.001,100)
            ans=[brentq(f,a,b) for a,b in zip(grid,grid[1:]) if f(a)*f(b)<0]
            print(name,i,'roots',ans,[(round(f(t),4),round(evaluate_edge(g,t)[1],4)) for t in [.1,4/9,1,4/3,1.8,2.3,2.65]])
