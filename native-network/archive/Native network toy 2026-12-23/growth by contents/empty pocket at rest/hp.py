# separate check, 40 digits, angles from face normals in coordinates instead of formulas
import sys;from z import *;import mpmath as mp;mp.mp.dps=40
sl,L=slices()
for fn in sys.argv[1:]:
    w=W(sl[0] if fn.startswith('d_0') else sl[1]);x=np.load(fn);q=[mp.exp(mp.mpf(float(a))) for a in x];ang=[mp.mpf(0)]*w.ne;vol=defaultdict(lambda:mp.mpf(0));ar=defaultdict(lambda:mp.mpf(0))
    for t in range(len(w.T)):
        Q=[q[e] for e in w.te[t]];a=mp.sqrt(Q[0]);x2=(Q[0]+Q[1]-Q[3])/2/a;y2=mp.sqrt(Q[1]-x2**2);x3=(Q[0]+Q[2]-Q[4])/2/a;y3=((Q[1]+Q[2]-Q[5])/2-x2*x3)/y2;z2=Q[2]-x3**2-y3**2;assert z2>0;P=[mp.matrix([0,0,0]),mp.matrix([a,0,0]),mp.matrix([x2,y2,0]),mp.matrix([x3,y3,mp.sqrt(z2)])]
        cr=lambda u,v:mp.matrix([u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]]);dt=lambda u,v:sum(u[i]*v[i] for i in range(3))
        for j,(i1,i2) in enumerate(PR):
            k,l=[z for z in range(4) if z not in (i1,i2)];e=P[i2]-P[i1];u=cr(e,P[k]-P[i1]);v=cr(e,P[l]-P[i1]);ang[w.te[t,j]]+=mp.acos(dt(u,v)/mp.sqrt(dt(u,u)*dt(v,v)))
        vol[w.cell[t]]+=a*y2*mp.sqrt(z2)/6;c=cr(P[2]-P[1],P[3]-P[1]);ar[w.face[t]]+=mp.sqrt(dt(c,c))/4
    R=[mp.mpf(0)]*w.nv
    for e,(a,b) in enumerate(w.E):
        r=mp.sqrt(q[e])*(1-ang[e]/2/mp.pi)/2;R[a]+=r;R[b]+=r
    V0=8/mp.sqrt(27);d=[1-a/2/mp.pi for a in ang];print(fn,'vertex error',mp.nstr(max(abs(r) for r in R),3),'face error',mp.nstr(max(abs(a/mp.sqrt(6)-1) for a in ar.values()),3),'volume %.4f..%.4f total %.4f'%(min(vol.values())/V0,max(vol.values())/V0,sum(vol.values())/V0),'bend %.4f..%.4f'%(min(d),max(d)),'share of cage edges bent over .01: %.2f'%np.mean([abs(d[e])>.01 for e in range(w.ne) if w.kind[e]==2]))
