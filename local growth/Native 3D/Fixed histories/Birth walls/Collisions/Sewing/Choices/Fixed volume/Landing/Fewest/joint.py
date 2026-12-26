"""Minimize total arrows over length assignments, one shared metric per edge.
Only paths already present in the web are available. No angle-dependent choice."""
from ties import *
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import coo_matrix
import time
def solve(name):
    t0=time.monotonic();r=read(name);g,w=catalog(4,list(map(tuple,r['spots'])),34)
    R,_=shortest(g,w);p=g['pi'];orig=R[:,1]
    inv=p.ravel().argsort();bounds=np.r_[0,np.cumsum(np.bincount(p.ravel()))]
    def adjacent(k):return inv[bounds[k]:bounds[k+1]]//10
    cost=[];idx={};cols=[];rows=[];val=[];limits=[];seen=set()
    def push(terms,u):
        for a,b in terms:cols.append(a);val.append(b);rows.append(len(limits))
        limits.append(u)
    @lru_cache(None)
    def options(h):
        a,b=g['edges'][h]
        paths=paths2(w,g,int(a),int(b))
        z={}
        for d in paths:z.setdefault(radial(d),sum(d))
        assert z.pop(orig[h])==R[h,0]
        pairs=[(orig[h],-1)]
        for v,c in z.items():
            assert c>R[h,0]
            idx[len(cost)]=(h,v);pairs.append((v,len(cost)));cost.append(int(c-R[h,0]))
        if len(z)>1:push([(j,1) for v,j in pairs if j>=0],1)
        return pairs
    def add(h):
        e=p[h]
        ops=[options(k) for k in e]
        count=math.prod(map(len,ops));assert count<100000
        vals=np.array(list(product(*ops)),int)
        y=3*vals[:,:,0];t=g['T'][e]**2
        a=np.linalg.eigvalsh(gram(y+t,C));b=np.linalg.eigvalsh(gram(y-t,C))
        badset=(a[:,0]<1e-8)|(b[:,0]>-1e-8)|(b[:,1]<1e-8)
        for opt in vals[badset,:,1]:
            # At least one edge must take a different length.
            terms=[];h1=0
            for m,sel in enumerate(opt):
                if sel<0:terms+=[(j,-1) for v,j in ops[m] if j>=0]
                else:terms.append((sel,1));h1+=1
            push(terms,h1-1)
    todo=bad(g,orig);z=dict(label=name,initial=len(todo),solutions=[],status='capped')
    goal=None
    for step in range(120):
        for h in todo:
            assert h not in seen
            add(h);seen.add(h)
        if time.monotonic()-t0>65:break
        if not cost:z['status']='infeasible';break
        mat=coo_matrix((val,(rows,cols)),shape=(len(limits),len(cost))).tocsr()
        res=milp(np.array(cost,float),integrality=1,bounds=Bounds(0,1),constraints=LinearConstraint(mat,-np.inf,limits),options={'time_limit':6,'mip_rel_gap':0.})
        if not res.success:
            if res.status==2:z['status']='unique' if goal is not None else 'infeasible'
            break
        ids=np.flatnonzero(res.x>.5)
        assert max(mat@np.rint(res.x)-limits)<=0
        if goal is not None and res.fun>goal+.1:z['status']='unique';break
        x=orig.copy()
        for i in ids:
            k,v=idx[i];x[k]=v
        touched=np.unique(np.concatenate([adjacent(idx[i][0]) for i in ids]))
        todo=touched[bad(dict(pi=p[touched],T=g['T']),x)]
        if not len(todo):
            assert not len(bad(g,x))
            goal=int(round(res.fun))
            m=metric(g,np.stack([x,x],axis=1),1)
            print(name,'solution',step,goal,len(ids),round(m['raw'],5),flush=True)
            z['solutions'].append(dict(cost=goal,changed=[(int(idx[i][0]),idx[i][1]) for i in ids],metric=m))
            if len(z['solutions'])>=2:z['status']='multiple';break
            # Positive costs ensure no strict superset is another minimum.
            push([(int(i),1) for i in ids],len(ids)-1)
    z.update(steps=step+1,pieces=len(seen),seconds=time.monotonic()-t0)
    print(name,z['status'],len(seen),'pieces',step+1,'iterations',round(z['seconds'],2),flush=True)
    with (base/datetime.now().strftime('joint_'+name+'_%Y%m%d_%H%M%S.json')).open('x') as f:json.dump(z,f)
if __name__=='__main__':
    for name in sys.argv[1:]:solve(name);gc.collect()
