import os as _os;_R=_os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../..'))
import numpy as np
def rd(fs):
    R=[]
    for f in fs:
        for l in open(f):
            if l[0]!='#': R.append([float(x) for x in l.split()])
    return np.array(R)
S={3:rd([_R+'/web/Stretch test/w3_0.txt',_R+'/web/Stretch test/w3_1.txt'])}
a=rd([_R+'/web/Stretch test/w4_0.txt',_R+'/web/Stretch test/w4_1.txt']);S[4]=np.r_[a[a[:,1]<5],rd(['fill.txt'])]
for n in (3,4):
    kn=6*1.4548**3*(n+1);r=S[n];pl=0
    for D in np.unique(r[:,1]):
        q=r[r[:,1]==D];assert q[:,2].sum()==n**3,(n,D,q[:,2].sum());pl+=(2 if D else 1)*(q[:,2]@q[:,3])/n**3/3
    print('width %d plain average, all spots, gaps 0 to %d: %.1f of %.1f = %.2f'%(n,D,pl,kn,pl/kn))
    for k in (.0459,.0768):
        re=im=ld=0
        for D in np.unique(r[:,1]):
            q=r[r[:,1]==D];w=q[:,2]/n**3;A=(w*np.exp(1j*k*q[:,3])).sum();E=(w*np.exp(-k*q[:,3])).sum();g=(2 if D else 1)/3
            re+=g*np.angle(A)/k;im+=g*-np.log(abs(A))/k;ld+=g*-np.log(E)/k
        print('   strength %.4f: waves added, effective cost %.1f = %.2f of known (fading %.1f) | as likelihood %.1f = %.2f'%(k,re,re/kn,im,ld,ld/kn))
