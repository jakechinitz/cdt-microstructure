import json,os,math,numpy as np
H=os.path.expanduser('~/mnt/');vev=math.pi/24*2.3219**4;a=2.5273
def vol(sig,al):
    t=[0]*sig[0]+[1]*sig[1];D=np.ones((6,6));D[0,0]=0
    for i in range(5):
        for j in range(5):D[i+1,j+1]=0 if i==j else (1 if t[i]==t[j] else al)
    return math.sqrt(abs(np.linalg.det(D)/(-(2**4)*math.factorial(4)**2)))*a**4/vev
def read(p):
    R=[json.loads(l) for l in open(p) if l.endswith('\n')];R=R[len(R)//2::50];k=R[-1].get('k4');o=[]
    for j in range(len(R[0]['slots'])):
        S=[r['slots'][j] for r in R];o.append([np.mean([s['N0']/s['N41'] for s in S]),np.mean([s['N32']/s['N41'] for s in S]),np.mean([s['N41'] for s in S])])
    return k,o
C={3:(2.20205311516,.326138328034),5:(3.4215623928143537,.5849849021308499),1:(2*math.log(2),0.)}
def show(nm,r,k4,y,x):
    k0,d=C[r];al=(3*r*r+1)/4;s=(-(k0+6*d)*y+k4*(1+x)+d)/(1+x);v=[(vol((4,1),g*al)+x*vol((3,2),g*al))/(1+x) for g in(1,-1)]
    print('%-26s r=%d k4 %.4f N0/N41 %.4f N32/N41 %.3f | ln webs per piece %.3f | per event volume: Euclid %.3f Lorentz %.3f'%(nm,r,k4,y,x,s,s/v[0],s/v[1]))
show('October native 8k',1,.906,.175,1.33)
for nm,r,p in(('16k flat',3,'ordinary3_Fresh16k01/measurement/profiles.jsonl'),('32k grown',3,'ordinary3_Grown32k01/measurement/profiles.jsonl'),('16k flat',5,'ordinary5_Fresh16kFrozen01/measurement/profiles.jsonl'),('32k grown',5,'ordinary5_Grown32k01/measurement/profiles.jsonl')):
    try:
        k,o=read(H+p)
        for j,(y,x,n) in enumerate(o):show(nm+' web %d (%d)'%(j+1,n),r,k,y,x)
    except Exception as e:print(nm,r,repr(e)[:200])

# ceiling for every r: ln webs per piece <= critical k4 at Delta = 0, k0 >= 0
print('ceiling 0.906 per piece; smallest event content of a piece and the ceiling per event volume:')
for r in (3,5,7,9,15):
    al=(3*r*r+1)/4;m=min(vol(t,g*al) for t in((4,1),(3,2)) for g in(1,-1));print(' r',r,'%.3f'%m,'ceiling %.3f'%(.906/m))
