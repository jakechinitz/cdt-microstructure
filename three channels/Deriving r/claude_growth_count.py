exec(open('/tmp/pt.py').read().split("if __name__")[0])
import math
st=[(0,1),(0,2),(0,3),(0,4)]
for k in range(3):
    rng=np.random.default_rng(100+k)
    print('five-cell star (one cell on each side), 2-2: ranks at tol 1e-5,1e-7,1e-9:',[rank(5,st,[(),(1,2,3),(0,2,3),(0,1,3),(0,1,2)],4,19,6,t) for t in(1e-5,1e-7,1e-9)],' four-cell star, 3-1:',[rank(4,st[:3],[(0,),(1,2,3),(1,2,3),(1,2,3)],4,7,6,t) for t in(1e-5,1e-7,1e-9)])
print('arm keeping all three facets on its own side:',rank(4,st[:3],[(0,),(1,1,1),(2,2,2),(3,3,3)],4,7))
# cells needed: tree of V cells shows 2V+2 facets
for r in range(1,10):
    a=(1+3*r+0-2)/2;b=(4*r-2)/2
    print('r',r,'cells 3-1',a,'2-2',b,'new cells per time face',(a-1)/3,(b-1)/4)
def vol(sig,al):
    # squared 4-volume from Cayley-Menger; time edges squared al (sign +: Euclidean, -: Lorentzian)
    n=5;t=[0]*sig[0]+[1]*sig[1];D=np.ones((6,6));D[0,0]=0
    for i in range(5):
        for j in range(5):D[i+1,j+1]=0 if i==j else (1 if t[i]==t[j] else al)
    return math.sqrt(abs(np.linalg.det(D)/(-(2**4)*math.factorial(4)**2)))
a=2.5273;vev=math.pi/24*2.3219**4;print('event volume',vev)
for r in(1,3,5,7):
    al=(3*r*r+1)/4;o=[]
    for s in(1,-1):
        for x in(.7,1.3):o.append((vol((4,1),s*al)+x*vol((3,2),s*al))/(1+x)*a**4/vev)
    print('r',r,'alpha',al,'events per piece %.2f to %.2f'%(min(o),max(o)),'layer height %.2f'%(a*math.sqrt(al+3/8)))
