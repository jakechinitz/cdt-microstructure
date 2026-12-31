"""Spatial origin shifted by pi/2. Reuse original frozen material fields."""
from plant import *
from reader import magnet
def field(v,m):
    x=m['x'];t=m['t'];ls=m['layers']
    l,nt,w=spatial(v,t)
    b=magnet(l,nt,w,t,ls,x)
    z=np.array([[v['B'] for v in r] for r in b])
    c=np.cos(np.arange(-3,3)*np.pi/3);s=np.sin(np.arange(-3,3)*np.pi/3)
    out={}
    for side,p,q in [('odd',z[0]-z[1],c),('even',z[0]+z[1],s)]:
        for j,key in enumerate(('B','unit')):
            y=q@p[:,j]/6
            out[key+'_'+side]=np.array([y[2],-y[0],y[1],y[3],y[4]])
    return out
def repeat(i,k):
    a=work/f'copy_{i}_{k}'
    key=json.loads((a/'key.json').read_bytes())
    d,src=archived(i,k);assert src==key['sha']
    with np.load(a/'markers.npz') as f:marks=dict(f)
    z=dict(marks,disk=np.array(key['disks']))
    z['x'][:,2]-=np.pi/2
    disk=z['disk']
    negative=np.cos(z['x'][disk,2].mean(1))<0
    assert .25<=negative.mean()<=.75
    drive=list(sources(z,key['s']+15430))[4:]
    rec=[];answers={};cases=[]
    for j,(_,name,oldflip) in enumerate(drive):
        assert np.array_equal(oldflip,np.array(key['orders'][2*j])^negative)
        for sg in (1,-1):cases.append((name,sg,~oldflip if sg==1 else oldflip))
    output={}
    mc=d[1][disk,0]
    for idx in np.random.default_rng(key['s']+607).permutation(8):
        name,sg,flip=cases[idx]
        guard.gate()
        g=api.Geometry(d);counts=g.counts().copy()
        for r,s,u,w in mc[flip]:force(g,r,s,u)
        g.audit(bool(idx==0))
        assert np.array_equal(g.counts()[3:],counts[3:])
        _,m,p=g.pack();assert np.array_equal(d[1],m)
        v=p[:,1:6].astype('i4');del p
        for r,s,u,w in mc[flip][::-1]:force(g,u,w,r)
        assert np.array_equal(canonical(g.pack()[2][:,1:6]),canonical(d[2][:,1:6]))
        del g
        ans=field(v,marks)
        output[name,sg]=ans
        rec.append(dict(name=name,sg=sg,order=flip,checksum=hashlib.sha256(v.tobytes()).hexdigest(),ans=ans))
    for typ in output['plus',1]:
        answers[typ]=np.stack([(output[name,1][typ]-output[name,-1][typ])/2 for name in ('plus','cross','trace','sham')])
    put(a/'phase_repair.json',dict(source=src,signs=[int(negative.sum()),int((~negative).sum())],rows=rec,answers=answers,plan=sha(work/'SPATIAL.md'),script=sha(Path(__file__))))
    print(i,k,negative.sum(),len(disk),guard.mem(),flush=True)
if __name__=='__main__':
    job=guard.limit()
    for k in times:
        for i in (0,1):
            if not (work/f'copy_{i}_{k}'/'phase_repair.json').exists():repeat(i,k)
