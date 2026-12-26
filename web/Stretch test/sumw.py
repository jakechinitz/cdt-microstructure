import numpy as np
for n in (3,4):
    R=[];
    for p in (0,1):
        for l in open('w%d_%d.txt'%(n,p)):
            if l[0]=='#': print(l.strip());continue
            try: R.append([float(x) for x in l.split()])
            except: print(l.strip())
    R=np.array(R);tot=0;print('box',n,'runs',len(R),'not real',int((R[:,4]>0).sum()))
    for D in np.unique(R[:,1]):
        q=R[R[:,1]==D];m=(q[:,2]*q[:,3]).sum()/q[:,2].sum();tot+=(2 if D else 1)*m/3;print('  gap %d spots covered %d of %d: mean %.2f  range %.1f to %.1f'%(D,q[:,2].sum(),n**3,m,q[:,3].min(),q[:,3].max()))
    k=6*1.4548**3*(n+1);print('  total %.1f known %.1f ratio %.2f'%(tot,k,tot/k))
