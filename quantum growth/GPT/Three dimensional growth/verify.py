from accel import analytic,packet
from math import sqrt
import numpy as np, csv
from scipy.sparse import load_npz,diags
from scipy.sparse.linalg import expm_multiply
def thresholds():
    with open('startscan.csv','x',newline='') as f:
        w=csv.writer(f);w.writerow('K sd relative_width acc_097 acc_099'.split())
        for k in range(1,161):
            x,v=packet(k);Y,A,C=analytic(x,v,6)
            sd=np.sqrt(v**2@(x+1-Y)**2)
            w.writerow([k,sd,sd/Y,2*(C-.97*A)/Y,2*(C-.99*A)/Y])
def short():
    for tag in ['box3_10','skew18']:
        data=np.load(tag+'.npz')
        B=len(data['nb']);size=data['levels'][:5].sum()
        A=load_npz(tag+'_A.npz')[:size,:size]
        n=data['n'][:size];H=diags(-1.98*n)-A
        v=np.zeros(size);v[0]=1
        dt=.0001
        m=abs(expm_multiply(-1j*dt*H,v))**2@n
        print(tag,m/dt**2,B/16)
        assert abs(m/dt**2-B/16)<1e-7
def check():
    for name in ['skew18_cut18_-1.98','box3_10_cut10_-1.98']:
        v=np.genfromtxt(name+'.csv',delimiter=',',names=True)
        print(name,v['normerr'].max(),v['energyerr'].max())
    # parity gauge, scalar phase solution and transported fraction
    for r in [.85,.99]:
        t=np.linspace(.1,5,41)
        w=2*np.sqrt(1-r*r)
        theta=lambda s:2*np.arctan(np.sqrt((1-r)/(1+r))*np.tanh(w*s/2))
        F=lambda s:1+(np.cosh(w*s)-1)/(1+r)
        assert max(abs((1-r)/(np.cos(theta(t))-r)-F(t)))<2.e-10
        eps=1.e-5
        assert max(abs((theta(t+eps)-theta(t-eps))/(2*eps)-2*(np.cos(theta(t))-r)))<1.e-8
        assert max(abs((np.log(F(t+eps))-np.log(F(t-eps)))/(2*eps)-2*np.sin(theta(t))))<1.e-8
short();check();thresholds()
