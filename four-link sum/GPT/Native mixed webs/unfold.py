from arrows import *
from types import SimpleNamespace
def unfold(D):
    # v0..3 form the wall. Heights of v4 and v5 have opposite signs.
    G=(D[0,1:,None]+D[0,None,1:]-D[1:,1:])/2
    b=G[:3,:3]
    if np.linalg.matrix_rank(b)<3:return None,None,None
    U=np.linalg.solve(b,G[:3,3:]); k=np.diag(G[3:,3:]-U.T@b@U)
    assert k[0]*k[1]>0
    q=U[:,0]-U[:,1]
    hh=np.sqrt(np.abs(k));a=U@(hh[::-1]/hh.sum())
    return float(q@b@q+np.sign(k[0])*hh.sum()**2),float(min(1-a.sum(),min(a))),k
def local(D,n):
    # An explicitly Euclidean distance table. Extract all new internal deficits.
    w=SimpleNamespace(X=None,tick=np.zeros(6),sp=lambda i,j:D[i,j])
    Q=[tuple(sorted((*z,4,5))) for z in comb(range(4),3)] if n==4 else [tuple([0,1,2,3,k]) for k in [4,5]]
    h=measures(w,Q)[2]
    def Gram(p):
        V=D[np.ix_(p,p)]
        return (V[0,1:,None]+V[0,None,1:]-V[1:,1:])/2
    h['min_eig']=min(np.linalg.eigvalsh(Gram(p))[0] for p in Q)
    if n==4:
        ang=np.zeros(4)
        for p in Q:
            B=np.r_[-np.ones((1,4)),np.eye(4)];M=B@np.linalg.inv(Gram(p))@B.T
            for i,j in comb(range(3),2):
                ang[p[3-i-j]]+=np.arccos(np.clip(-M[i,j]/np.sqrt(M[i,i]*M[j,j]),-1,1))
        h['deficits']=(2*np.pi-ang).tolist()
    return h
if __name__=='__main__':
    w=Patch((1,2),3.4)
    z=next(z for z in map(json.loads,open('choices.jsonl')) if z['S']==[1,2] and z['kind']=='alternative')
    a,b=map(set,z['old']);ids=sorted(a&b)+sorted(a^b)
    D=np.array([[w.sp(i,j) if i!=j else 0 for j in ids] for i in ids])
    tk=w.tick[ids].astype(float);t=(tk[:,None]-tk[None,:])**2/9
    X=np.r_[np.c_[n3,np.zeros(4)],[[0,0,0,1],[0,0,0,-1]]]
    reg=((X[:,None,:]-X[None,:,:])**2).sum(2)
    out=dict(ids=[w.id[i] for i in ids],ticks=tk.tolist())
    for name,M in [('regular',reg),('Euclidean',D+t),('Lorentzian',D-t)]:
        d,h,k=unfold(M)
        f=dict(assigned=M[4,5],unfolded=d,min_barycentric=h,heights=k.tolist() if k is not None else None)
        if name!='Lorentzian':
            flat=M.copy();flat[4,5]=flat[5,4]=d
            f.update(original=local(M,2),replacement=local(M,4),flat=local(flat,4) if h>1e-7 else 'degenerate')
            if h>1e-7:
                for field in ('total','volume'):assert abs(f['flat'][field]-f['original'][field])<1e-7
        print(name,f['assigned'],d,h,k,flush=True)
        out[name]=f
    with open('unfold_checked.json','x') as f:json.dump(out,f,indent=2)
