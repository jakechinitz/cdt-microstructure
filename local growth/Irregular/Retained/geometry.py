from retained import *
class Update:
    def __init__(self,par=None,reset=False,synchronous=True):
        self.synchronous=synchronous
        self.par=par;self.reset=reset;self.prev=None;self.stats=[]
    def __call__(self,m,settings):
        n=len(m)
        if not m.any():
            self.prev=None
        g=layout(m,settings,self)
        return g
def layout(m,settings,self):
    n=len(m);ids=np.arange(n**3,dtype=np.int32).reshape(m.shape)
    mask=m.ravel();counts=1+26*mask.astype(np.int32)
    off=np.cumsum(counts,dtype=np.int32)-counts;N=int(counts.sum())
    parent=np.repeat(ids.ravel(),counts);sub=np.arange(N,dtype=np.int32)-off[parent]
    adj=np.full((N*2,4),-1,np.int32);J=adj[N:]
    def fill(p,q,items):
        if not len(p):return
        a,k,b=np.asarray(items,np.int32).T
        J[p[:,None]+a,k]=q[:,None]+b
    fine=off[mask];fill(fine,fine,common);J[off[~mask],0]=off[~mask]
    for i,(port,plus,minus) in enumerate(cross):
        j=np.roll(ids,-1,i).ravel()
        J[off+port[0]*mask,port[1]]=off[j]
        both=mask&mask[j]
        fill(off[both],off[j[both]],plus);fill(off[j[both]],off[both],minus)
        for d,y in enumerate([off[mask&~mask[j]],off[j[~mask&mask[j]]]]):fill(y,y,caps[i][d])
    assert J.min()>=0 and np.all(np.diff(np.sort(J,axis=1),axis=1)>0)
    pos=np.empty((N*2,3));h=np.where(mask[parent],1/3,1.)
    W=np.empty((N*2,4));w=W[N:]
    for j in range(3):
        xyz=(parent//(n**(2-j)))%n
        pos[:N,j]=xyz+A[sub,j]/3
        pos[N:,j]=xyz+(B[sub,j]+.25)*h
    for a in range(4):w[:,a]=np.maximum(h,h[J[:,a]])
    D=np.eye(3)

    steps,repeats,bits=settings
    active=np.zeros(N*2,bool)
    if m.any():
        old,base,c0=self.prev
        change=m&~old
        ring=np.logical_or.reduce([change]+[np.roll(change,d,i) for i in range(3) for d in (-1,1)])
        active[:N]=ring.ravel()[parent];active[N:]=active[:N]
        if self.par is not None:
            keys=features(m,J,sub,parent)
            w*=np.exp(self.par)[keys]
            del keys
        # keep old offsets at survivors, seed children with old owner's offset
        if self.reset:c=np.zeros((N*2,3))
        else:
            owner=base[parent]+sub*old.ravel()[parent]
            c=np.vstack([c0[owner],c0[owner+len(c0)//2]])
            del owner
        self.prev=None
        del c0
        e=edges(pos,J,n,N,F)
        initial=active.mean()
        for it in range(repeats+1):
            refine(J,e,w,c,steps,bits,active,self.synchronous)
            r=c[J];r+=e;r-=c[N:,None,:]
            U=energy(r,w,J,parent,n**3)
            if it==repeats:break
            adjust(r,w,J,parent,smooth(U,n,5)-np.eye(3))
            del r,U
        D=U.mean(0)
        self.stats.append(dict(density=m.mean(),initial=initial,final=active.mean(),D=D.tolist(),maxoffset=np.max(np.abs(c)),max_rate=np.max(w.sum(1)/h**3)))
        del e,r,U
        pos+=c@np.linalg.inv(F.T)
    else:c=np.zeros((N*2,3))
    self.prev=(m,off,c)
    reverse(adj,W,N)
    vol=np.tile(h**3,2)
    return SimpleNamespace(n=n,N=N,adj=adj,w=W,vol=vol,pos=pos,D=D,factor=4*(n/L)**2/vol,
                anchor=off,parent=parent,sub=sub,mask=m)

def coeff():return np.array(json.loads((root/'fit_20261226_122447_216285'/'coeff.json').read_text()))
def evaluate_run(o,tag,n,case,steps,repeats,rule,seed,axis=(1,-1,0),ridge=4.,bits=131072,par=None):
    if case=='fit':par=coeff()
    g=Update(par,case=='reset')
    eng.prepare=g
    r=eng.test(n,seed,rule,(steps,repeats,bits),axis,ridge,fast=True)
    r['stats']=g.stats;r['case']=case
    save(o/(tag+'.json'),r)
    print(tag,r['force_calls'],r['peak'],flush=True)
if __name__=='__main__':
    o=outdir('pilot')
    for rule in ('threshold','seed'):
        for tag,steps,repeats in [('fit',14,0),('warm',4,3),('reset',4,3)]:
            evaluate_run(o,tag+rule,21,tag,steps,repeats,rule,302,axis=(1,0,0))
