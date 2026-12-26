"""Controls, slice means and crossing tests. Kinetic sign, Lambda and geometry are independent."""
import numpy as np, csv,itertools,datetime
from pathlib import Path
from volume import key,T,sites
from evolve import read,legal
out=Path('checks_'+datetime.datetime.now().strftime('%H%M%S_%f'))
out.mkdir()
def save(name,rows):
    with (out/(name+'.csv')).open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def volumes():
    base=read('volume_regular')
    wide=read('volume_wide')
    assert len(wide)==19
    def offset(m):return int(np.min([p for i,p in enumerate(sites) if (m>>i)&1],axis=0).sum())
    def extract(r):return np.array([r[str(t)] for t in T])
    lookup={key(m):m for m in base}
    v=[np.zeros(len(T))]
    for m in range(1,256):
        rep=lookup[key(m)]
        a=extract(base[rep])
        b=np.roll(a,offset(m)-offset(rep))
        assert b[0]==b[-1]==0
        v.append(b)
    v=np.array(v)
    print('volume error wide',max(np.max(abs(v[m]-extract(r))) for m,r in wide.items()),'outer',max(r['outer'] for r in [*base.values(),*wide.values()]),'metric',max(r['signature_error'] for r in [*base.values(),*wide.values()]))
    print('tails',abs(v[:,T>=8]).max(),'max',v.max(),v[255])
    np.savetxt(out/'volumes.csv',np.c_[np.arange(256),v],delimiter=',',header='mask,'+','.join(map(str,T)),comments='')
    return v

t=np.pi*np.arange(801)/200
def sim(A,n,c,k=.0459,lam=0.,sg=1):
    H=-sg*A+np.diag(k*c+lam*n)
    e,q=np.linalg.eigh(H)
    p=abs(q@(np.exp(-1j*e[:,None]*t)*q[0,:,None]))**2
    assert abs(p.sum(0)-1).max()<1e-10
    return p
def measure(p,n):
    m=n@p
    return m,np.sqrt(np.maximum(0,n**2@p-m**2))
def run():
    v=volumes()
    main=read('main')
    raw=read('strip')
    assert all(legal(r) for r in raw.values()) and len(raw)==8
    rows=[]
    for lab,M,table in [('square',4,main),('cube',8,main),('strip',4,raw)]:
        masks=np.arange(2**M)
        n=np.array([int(i).bit_count() for i in masks])
        A=(n[masks[:,None]^masks]==1).astype(float)
        c=np.array([0. if not m else table[int(m)//(int(m)&-int(m)) if lab=='strip' else m]['cost'] for m in masks])
        ref=sim(A,n,c)
        dark=sim(A,n,c,lam=.01)
        for k,lam,sg in [(.0459,0,1),(-.0459,0,1),(.0459,.01,1),(-.0459,.01,1),(.0459,.01,-1),(.0459,1.,1),(.0459,1.,-1),(.0768,0,1)]:
            p=sim(A,n,c,k,lam,sg)
            m,s=measure(p,n)
            row=dict(geometry=lab,k=k,lam=lam,hop_sign=sg,at_half=m[50],at_peak=m[100],at_return=m[200],std_half=s[50],std_peak=s[100],std_return=s[200],max_delta_mean=abs(m-n@ref).max(),max_TV_no_lambda=(abs(p-ref).sum(0)/2).max(),max_TV_vs_positive_dark=(abs(p-dark).sum(0)/2).max())
            if lab=='cube' and k==.0459 and sg==1:
                vm=v.T@p
                sd=np.sqrt(np.maximum(0,(v.T**2)@p-vm**2))
                row.update()
                np.savetxt(out/('slices_'+str(lam)+'.csv'),np.c_[t,vm.T,sd.T],delimiter=',',header='tau,'+','.join('mean'+str(x) for x in T)+','+','.join('std'+str(x) for x in T),comments='')
                print('lambda',lam,'2.5 means',vm[7,[50,100,200]],'sd',sd[7,[50,100,200]])
            rows.append(row)
    save('controls',rows)
def crossing():
    rows=[]
    one=read('main')[1]['cost']
    for cap,pile in [(1,1),(2,1),(3,1),(2,2)]:
        # Pile test permits only a second copy of a single direction, no unverified mixed stacks
        states=[s for s in itertools.product(range(pile+1),repeat=4) if sum(s)<=cap]
        n=np.array([int(np.prod(np.add(s,1)))-1 for s in states])
        h=np.array([sum(s) for s in states])
        edges=(np.abs(np.array(states)[:,None]-states).sum(2)==1)
        for step in ['event','family']:
            A=edges.astype(float)
            if step=='event':A*=abs(n[:,None]-n)==1
            for pair in [0,1.98,3*one,1.98*5]:
                for triple in ([0.,7*one,9.90] if cap==3 else [0.]):
                    c=np.array([{0:0.,1:one,2:6.15,3:pair,7:triple}[a] for a in n])
                    p=sim(A,n,c)
                    m,s=measure(p,n)
                    flip=sim(A,n,c,sg=-1)
                    # For any family increment the bipartition uses h, even where n jumps by two.
                    assert np.max(abs(p-flip))<1e-10
                    rows.append(dict(cap=cap,pile=pile,step=step,pair=pair,triple=triple,states=len(n),reachable=int((p.max(1)>1.e-15).sum()),mean_at_pi_over_4=m[50],sd_at_pi_over_4=s[50],max_mean=m.max(),max_pair=p[n==3].sum(0).max(),max_triple=p[n==7].sum(0).max()))
    save('crossings',rows)
run()
crossing()
print(out)
