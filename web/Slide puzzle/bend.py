from lib import *
import sys
for m in (2,3):
    z=np.load('patch%d.npz'%m);V,F,tick=z['V'],z['full'],z['tick'];VT=[tuple(int(q) for q in v) for v in V]
    Lk=Links(lambda v,k:(0,1,0,0) if k==0 and v[0]==0 and all(0<=v[x]<m for x in (1,2,3)) else None);c={}
    def L(a,b):
        if a>b:a,b=b,a
        if (a,b) not in c: c[a,b]=Lk.sp(VT[a],VT[b])+(tick[a]-tick[b])**2/9
        return c[a,b]
    D=np.array([[[0 if i==j else L(s[i],s[j]) for j in range(5)] for i in range(5)] for s in F]);G=(D[:,0,1:,None]+D[:,0,None,1:]-D[:,1:,1:])/2;B=np.r_[-np.ones((1,4)),np.eye(4)];U=B@np.linalg.inv(G)@B.T
    ang=collections.defaultdict(float);ar={}
    for i,j in itertools.combinations(range(5),2):
        r=[x for x in range(5) if x not in (i,j)];t=np.arccos(np.clip(-U[:,i,j]/np.sqrt(U[:,i,i]*U[:,j,j]),-1,1))
        for s,a,l in zip(F,t,D): 
            k=(s[r[0]],s[r[1]],s[r[2]]);ang[k]+=a;p,q,d=l[r[0],r[1]],l[r[1],r[2]],l[r[0],r[2]];ar[k]=np.sqrt(max(0,2*(p*q+q*d+d*p)-p*p-q*q-d*d))/4
    lo=np.array([-.0]*4);cen=np.array([.5]+[(m-1)/2]*3)
    X0=V@E;rad=np.linalg.norm(X0-cen@E,axis=1);R=4.2
    # distance to the patch (its solid block of layer 0)
    g=np.linspace(-.5,m-.5,4*m+1);P=np.array([(.5,a,b,d) for a in g for b in g for d in g])@E
    edge=np.array([(.5,a,b,d) for a in g for b in g for d in g if max(abs(np.array([a,b,d])-(m-1)/2))>m/2-1e-9])@E
    bent=[];S=0
    for k,a in ang.items():
        if (rad[list(k)]<rad.max()-2.3).all():
            de=2*np.pi-a
            if abs(de)>1e-7: S+=ar[k]*de;x=X0[list(k)].mean(0);bent.append((abs(ar[k]*de),np.linalg.norm(edge-x,axis=1).min(),np.linalg.norm(P-x,axis=1).min()))
    b=np.array(bent);print('size %d | bent triangles %d | sum area x angle %.2f | farthest from the edge of the patch %.2f links, 95 percent of the bending within %.2f | window reaches about %.1f'%(m,len(b),S,b[:,1].max(),np.sort(b[:,1])[np.searchsorted(np.cumsum(b[np.argsort(b[:,1]),0]),.95*b[:,0].sum())],rad.max()-2.3))
