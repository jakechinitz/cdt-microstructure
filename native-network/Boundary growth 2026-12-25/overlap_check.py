"""Reconstruct additive isolated fronts from recorded births on Claude's live histories."""
import csv
import numpy as np
from pathlib import Path
src=Path(__file__).resolve().parent/'../Space from bits 2026-12-25'
rows=[]
for name in ['live','fresh']:
    count=0
    for line in (src/(name+'_histories.txt')).read_text().splitlines():
        if line.startswith('RUN'):
            h=line.split(); data=[]
        elif line.startswith('END'):
            t,K,E,B=np.array(data).T
            assert sum(B)==int(h[9]) and np.array_equal(t,np.arange(len(K)))
            delta=3*(t-1);delta[:4]=[0,3,3,7]
            extra=np.convolve(B,delta.cumsum())[:len(K)]
            use=(K<0.15*(np.rint(K[0]**(1/3))+B.cumsum())**3)&(extra>K[0])
            assert use.sum()>=3
            k=((K-K[0])[use]/extra[use])
            kap=np.median(k[-8:]);rho=(E/K)[use].mean()
            if h[1]=='A':
                ix=np.where(use)[0][-8:]
                print('A measured C',np.polyfit(t[ix],np.log(K[ix])/3,1)[0]/(.001/2)**(1/3))
            p=[.002,.004,.008,.016][count%4] if h[1]=='F' else 0
            count+=1
            rows.append([h[1],h[7],kap,rho,k[0],k[-1],p,B[3:].sum(),p*(K[-1]-K[2]),p*(K[-2]-K[2]),np.median(((K[0]+extra[use])/K[use])[-8:]**(1/3)-1)])
        elif line.strip():data.append(list(map(float,line.split())))
with open('overlap_check.csv','w',newline='') as f:
    w=csv.writer(f);w.writerow('mode seed kappa EperK first last p postbirths expected_F previous_F width_error'.split());w.writerows(rows)
for key in ['A','B','C','D','AB','ABCD','F','ABCDF']:
    r=np.array([x[2:] for x in rows if x[0] in key]);k=r[:,0];rho=r[:,1]
    print(key,'k',k.mean().round(5),'range',k.min().round(5),k.max().round(5),'E/K',rho.mean().round(4),'naive width err',r[:,-1].mean().round(4))
    if key=='AB':cal=k.mean()
    if key=='A':
        from scipy.optimize import brentq
        coeff=k.mean()*rho.mean()
        z=brentq(lambda z:.001*coeff*(3*z/(1-z)**2-3*z*z/(1-z)+z**3)/(1-z)-1,.01,.9999)
        print('A slow / discrete C', (2*coeff/9)**(1/3),-np.log(z)/3/(.0005)**(1/3))
    if key=='F':print('prediction error k',np.max(abs(k/cal-1)),'events obs/exp/old',r[:,5:8].sum(0))
