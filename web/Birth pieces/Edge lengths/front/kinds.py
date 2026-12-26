import os as _os;_R=_os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)),'../../../..'))
import sys;sys.path.insert(0,_R+'/web/Birth pieces/Edge lengths/rest')
from ruleD2 import *
def geo(w,t,TM,lo=4,hi=None,inside=None):
    hi=hi or TM-5
    V=np.array([v for v,f in w.P]);nv=V.max()+1;tt=np.zeros(nv)
    for a,x in t.items():
        if a<nv: tt[a]=x
    ek=np.stack([V[:,i]*nv+V[:,k] for i,k in PR],1);ue,inv=np.unique(ek.ravel(),return_inverse=True);pi=inv.reshape(ek.shape);E=np.stack([ue//nv,ue%nv],1)
    res,multi=fewest(w,t,[tuple(e) for e in E]);T=tt[E[:,1]]-tt[E[:,0]];sp=np.array([0. if res[tuple(e)] is None else res[tuple(e)][0] for e in E])
    # two-way links: different sets of steps in different pieces
    F=np.array([f for v,f in w.P]);code=np.stack([sum(5**F[:,z] for z in range(i,k)) for i,k in PR],1)
    mn=np.full(len(E),1<<30);mx=np.zeros(len(E),int);np.minimum.at(mn,pi.ravel(),code.ravel());np.maximum.at(mx,pi.ravel(),code.ravel());two=mn!=mx
    L=sp+T**2/9;d=L[pi];u,first,iv=np.unique(np.round(d,6),axis=0,return_index=True,return_inverse=True);iv=iv.ravel()
    G=np.array(gv(jnp.array(d[first])));U=np.array(BM)@np.linalg.inv(G)@np.array(BM).T;key=[];wd=[];et=[]
    for q,(i,j) in enumerate(OPP):
        a,b,c=TRI[q];an=np.arccos(np.clip(-U[:,i,j]/np.sqrt(np.abs(U[:,i,i]*U[:,j,j])),-1,1));key.append((V[:,a]*nv+V[:,b])*nv+V[:,c]);wd.append(an[iv]);et.append(pi[:,TE[q]])
    k,f,ii=np.unique(np.concatenate(key),return_index=True,return_inverse=True);de=2*np.pi-np.bincount(ii,np.concatenate(wd));ed=np.concatenate(et)[f]
    x,y,z=L[ed].T;A=np.sqrt(np.maximum(0,2*(x*y+y*z+z*x)-x*x-y*y-z*z))/4
    a=k//nv//nv;b=k//nv%nv;c=k%nv;ok=(tt[a]>=lo)&(tt[c]<=hi)&(abs(de)>1e-7)
    if inside is not None: ok&=inside(a,b,c)
    out=collections.defaultdict(lambda:[0,0.])
    for q in np.nonzero(ok)[0]:
        kk=(int(tt[b[q]]-tt[a[q]]),int(tt[c[q]]-tt[b[q]]),tuple(np.round(sp[ed[q]],3)),round(float(de[q]),4),bool(two[ed[q]].any()));out[kk][0]+=1;out[kk][1]+=A[q]*de[q]
    return out,int(two.sum())
if __name__=='__main__':
    K={}
    for n in (4,5,6,7):
        TM=20+4*n;w=History(n,TM,[(0,0,0,8)]);K[n],tw=geo(w,w.ticks(),TM);print('width',n,'sum %.3f'%sum(v[1] for v in K[n].values()),'kinds',len(K[n]),'two-way links',tw,'part on two-way loops %.3f'%sum(v[1] for k,v in K[n].items() if k[4]),' %.0fs'%(time.time()-t0),flush=True)
    al=set().union(*K.values());rows=[]
    for k in al:
        c=np.polyfit([4,5,6,7],[K[n][k][1] if k in K[n] else 0 for n in (4,5,6,7)],2);rows.append((c[0],k,[K[n][k][0] if k in K[n] else 0 for n in (4,5,6,7)]))
    print('n^2 total %.4f'%sum(r[0] for r in rows),' on two-way loops %.4f'%sum(r[0] for r in rows if r[1][4]),' on others %.4f'%sum(r[0] for r in rows if not r[1][4]))
    g=collections.defaultdict(float)
    for r in sorted(rows,key=lambda r:-abs(r[0]))[:26]: print('%8.3f'%r[0],'ticks',r[1][:2],'space^2',tuple(float(z) for z in r[1][2]),'missing angle',r[1][3],'two-way' if r[1][4] else '','counts',r[2])
