from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from evaluate import *
# Reuse the established builder and retain arrow data for the front test.
import landing
def gather(n):
    L=16+3*n
    cache=[]
    def grab(*arg):
        w=History(*arg);cache.append(w);return w
    landing.History=grab
    try:g=geometry(n,[o],L)
    finally:landing.History=History
    w=cache[0]
    assert not g['issues'][0]
    indeg=np.bincount(list(w.arrows.values()),minlength=len(g['tt']))
    g.update(missing=4-indeg,pts=w.pts,arrows=w.arrows)
    return g
def stars(g,s,tag=None):
    pi=g['pi'];t=g['tt'];nv=len(t);V=g['V'];L=g['L']
    q=s+g['T']**2/9
    free=g['unit']<0
    changed=free&(abs(s-g['seed'])>1e-7)
    law=free.astype(int)+changed.astype(int)
    sv=law[pi].max(axis=1)
    birth=(g['missing']>0)&(t>=8)
    sm=birth[V].any(axis=1)
    if tag is not None:sm=tag
    tr0=np.array(tr)
    # one wedge per incidence, named by its full simplex geometry and the triangle
    vals=[];keys=[];weights=[];areas=[];marked=[];hinge=[];front=[]
    for l in range(0,len(pi),10000):
        p=pi[l:l+10000];v=V[l:l+10000];z=t[v]
        a,h=np.nonzero((z[:,tr0[:,0]]>=4)&(z[:,tr0[:,2]]<L))
        if not len(a):continue
        f=v[a[:,None],tr0[h]]
        key=(f[:,0]*nv+f[:,1])*nv+f[:,2]
        U=B@np.linalg.inv(gram(q[p]))@B.T
        r,k=opp[h].T
        ang=np.arccos(np.clip(-U[a,r,k]/np.sqrt(U[a,r,r]*U[a,k,k]),-1,1))
        edges=p[a[:,None],TE[h]]
        x,y,b=q[edges].T
        ar=np.sqrt(4*x*y-(x+y-b)**2)/4
        keys.append(key);weights.append(ang);areas.append(ar)
        marked.append(sv[l+a]);hinge.append(law[edges].max(axis=1));front.append(sm[l+a])
        vals.append((l+a)*10+h)
    key,idx,rev=np.unique(np.concatenate(keys),return_index=True,return_inverse=True)
    rev=rev.ravel()
    ang=np.concatenate(weights);A=np.concatenate(areas)[idx]
    delta=2*np.pi-np.bincount(rev,ang)
    f=np.stack([key//nv//nv,key//nv%nv,key%nv],axis=1)
    star=np.zeros(len(key),int);np.maximum.at(star,rev,np.concatenate(marked))
    touched=np.bincount(rev,np.concatenate(front))>0
    face=np.concatenate(hinge)[idx]
    on=birth[f].any(axis=1)
    where=on.astype(int)+touched.astype(int) if tag is None else touched.astype(int)
    order=rev.argsort();pos=np.r_[0,np.cumsum(np.bincount(rev))]
    membership=np.concatenate(vals)[order]
    bent=np.flatnonzero(abs(delta)>1e-7)
    rows=Counter()
    for r in bent:
        c=membership[pos[r]:pos[r+1]]
        # group equal local metric stars up to incidence permutations
        forms=tuple(sorted((int(k%10),tuple(np.round(q[pi[k//10]]*9,6).tolist())) for k in c))
        sig=(int(star[r]),int(face[r]),int(where[r]),round(float(A[r]),9),round(float(delta[r]),9),forms)
        rows[sig]+=1
    res=[]
    for name,x in [('any',np.ones(len(key),bool)),('fixed',star==0),('seed',star==1),('repair',star==2),('away',where==0),('beside',where==1),('on',where==2),('fixed triangle',face==0),('free triangle',face>0)]:
        ix=(abs(delta)>1.e-7)&x
        res.append((name,int(sum(ix)),float(A[ix]@delta[ix])))
    return rows,res
if __name__=='__main__':
    out=here/datetime.now().strftime('stars_%Y%m%d_%H%M%S');out.mkdir()
    for n in map(int,sys.argv[1:]):
        g=gather(n);s=resolve(g)[0];rows,totals=stars(g,s)
        print(n,'types',len(rows),[(k,a,round(b,6)) for k,a,b in totals],flush=True)
        with (out/f'n{n}.json').open('x') as fh:json.dump(dict(summary=totals,rows=[[*z,a] for z,a in rows.items()]),fh)
        del g,rows;gc.collect()
