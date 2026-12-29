import csv,json,numpy as np
from scipy.stats import chi2
from fractions import Fraction as F
a=json.load(open('directed.json'))
pi=np.array([s['prob'] for s in a])
q=F(45,100)+F(1,7290)
up=3*F(1,7)*F(2,5*60)/3
down=F(1,7)*F(4,10*62)*F(62,60)/3
add=3*F(3,56)*F(4,10*60)*q
rm=F(3,56)*F(4,10*64)/3*F(64,4*60)*3*q
assert up==3*down and add==12*rm
P=np.zeros((18,18))
P[0,1:16]=float(up);P[1:16,0]=float(down)
P[0,16:]=float(add);P[16:,0]=float(rm)
I=np.eye(18);P+=np.diag(1-P.sum(1));D=np.diag(pi)
assert np.allclose(D@P,P.T@D)
Z=np.linalg.inv(I-P+pi)
V=D@Z+Z.T@D-D-np.outer(pi,pi)
G=np.array([[x['N4']==n for x in a] for n in [60,62,64]],float)
def visits(path):return np.array([int(r['visits']) for r in csv.DictReader(open(path))])
import sys
x,y=map(visits,sys.argv[1:] or ['production_test1.csv','production_test2.csv'])
print('per-child transitions (24 up/down, edge split up/down)',up,down,add,rm)
print('target',G@pi)
for v in [x,y,x+y]:
    N=sum(v);obs=v/N;diff=obs-pi
    stat=N*diff@np.linalg.pinv(V, rcond=1e-9)@diff
    se=np.sqrt(np.diag(G@V@G.T)/N)
    print('steps',N,'obs',G@obs,'SE',se,'z',G@diff/se)
    print('TV %.7f, max |z| %.3f, chi^2(17) %.3f, p %.4f'%(abs(diff).sum()/2,max(abs(diff)/np.sqrt(np.diag(V)/N)),stat,chi2.sf(stat,17)))
print('excluding the factor 1/3 in the split ratio and the reciprocal in the reverse would predict',72/118,'at 64')
