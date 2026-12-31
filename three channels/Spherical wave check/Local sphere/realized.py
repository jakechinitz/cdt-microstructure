from score import *
def realized(a):
    k=read(a/'key.json')
    with np.load(a/'markers.npz') as z:
        x,t,peak=z['x'],z['t'],z['peak']
    d=np.array(k['disks']);r,s,u,v=d.T
    F=np.stack([x[r,:2]-x[s,:2],x[u,:2]-x[v,:2]],axis=2)
    A,S,H=np.linalg.svd(F)
    invalid=S[:,1]<=1e-13
    a1,b1=(A@H)[:,:,0].T
    h=np.stack([a1*a1-b1*b1,2*a1*b1],axis=1)
    assert np.allclose((h*h).sum(1),1)
    h[invalid]=0 # retain denominator, undefined orientation contributes zero
    rows=[]
    for j in range(8):
        phase=np.cos(((t[r]-peak+20)%40-20)*np.pi/3)
        if j>=4:phase*=np.cos(x[d,2].mean(1))
        # In the maximizing case, use AB for True and CD for False.
        sg=np.where(k['orders'][2*j],1,-1)
        rows.append((sg*phase)@h/abs(phase).sum())
    return dict(n=len(d),unoriented=int(sum(invalid)),peakedness=np.median(S[:,1]/S[:,0]),rows=np.array(rows))
if __name__=='__main__':
    rows=[realized(work/f'copy_{i}_{k}') for k in times for i in [0,1]]
    d=np.array([r['rows'] for r in rows])
    print('counts',[r['n'] for r in rows])
    print('holdout mean',d[2:].mean(0).round(3),'mean abs',abs(d[2:]).mean(0).round(3))
    print('min target',d[2:,[0,1,4,5],[0,1,0,1]].min(0))
    p=work/'realized.json'
    b=(json.dumps(rows,indent=1,default=lambda x:x.tolist())+'\n').encode()
    if p.exists():assert p.read_bytes()==b
    else:
        with p.open('xb') as f:f.write(b)
