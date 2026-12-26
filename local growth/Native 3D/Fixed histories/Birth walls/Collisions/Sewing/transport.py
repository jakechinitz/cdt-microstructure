from run import *
def coin():
    # Same construction as Fixed histories/light_bridge.py.
    dirs=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
    pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
    V=np.array([np.linalg.eigh(np.einsum('a,aij->ij',v,pauli))[1][:,-1].conj() for v in dirs])/np.sqrt(2)
    return 2*V@V.conj().T-np.eye(4)
if __name__=='__main__':
    b=Block(4,[(0,0,0,8)],38)
    S=coin()
    rng=np.random.default_rng(55)
    rows=[]
    for info in sorted(count(b,23),key=lambda r:r['lost']):
        s=Sewn(b,23,info['delta'])
        assert s.wire_plan()==info['passed']
        x=rng.normal(size=(500,3))+1j*rng.normal(size=(500,3))
        abs_err=np.linalg.norm(s.push(s.push(x,S),S,True)-x)/np.linalg.norm(x)
        z=s.push(np.eye(500,256,dtype=complex),S)
        assert np.max(abs(z.conj().T@z-np.eye(256)))<1e-10
        sigma=np.linalg.svd(z[s.visible],compute_uv=False)
        info.update(restored_error=float(abs_err),fraction=float((sigma**2).mean()),perfect_modes=int((sigma**2>1-1e-9).sum()),worst_mode=float(sigma[-1]**2))
        print(info['delta'],info['fraction'],info['perfect_modes'],flush=True)
        rows.append(info)
        del s
    print('mean',sum(r['orbit']*r['fraction'] for r in rows)/125)
    write(here/datetime.now().strftime('transport_%Y%m%d_%H%M%S_%f.csv'),rows)
