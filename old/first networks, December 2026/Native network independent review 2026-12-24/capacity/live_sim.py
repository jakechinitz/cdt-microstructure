"""Single-bond evolution in a marked finite neighbourhood. No destination table."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[k]='1'
from live_masks import roles,bonds,K,N,action
import numpy as np
import csv,argparse
from pathlib import Path
from scipy import sparse as sp
from scipy.fft import dct
from scipy.integrate import simpson
from math import pi,sqrt
def construct(cap=50,r=1.,other='strict'):
    with np.load(Path(__file__).with_name('live_masks.npz')) as data:
        ok=data['holes']<=cap
        lx=np.cumsum(ok)-1
        i=lx[data['i']];j=lx[data['j']]
        take=ok[data['i']]&ok[data['j']]
        i=i[take].astype('i');j=j[take].astype('i')
        occ,lev,R,mult=[data[k][ok].astype('i') for k in ('occ','lev','roots','mult')]
        w=data['x'][take]*np.where(occ[i]!=occ[j],r,1)
    m=len(R);full=m-1
    # One lower patch, even under interchange of the two existing halves.
    # The two copies coincide at the start and the one-open-seam states.
    one=np.flatnonzero(lev==20)
    assert len(one)==5
    seam=next(x for x in one if int((N-1)^R[x]).bit_length()==21)
    shared=(i==seam)|(j==seam)|(i==full)|(j==full)
    y=w*np.where(shared&~((i==seam)&(j==full)),sqrt(2),1)
    L=sp.csr_matrix((y,(i,j)),shape=(m,m));A=sp.csr_matrix((w,(i,j)),shape=(m,m))
    # Empty patch = two free exterior ports. Attach the direct reclosure.
    count=m
    extra=[];edges=[]
    def new(b,s):
        nonlocal count
        z=count;count+=1;extra.append((b,s));return z
    down=new(20,10);edges.append((0,down,1.))
    up=[];rearrange=[];groups=[]
    for a in one:
        k=int((N-1)^R[a]).bit_length()-1
        if a==seam:
            assert y[(i==a)&(j==full)][0]**2<2.0001
            continue  # opening both contacts disconnects the marked exterior
        u,v=roles[k]
        hub=new(38,20);x=new(39,20)
        edges.extend([(a,hub,sqrt(2)),(hub,x,sqrt(2))])
        # Two transposed sheets over the role graph. The starting seam is 0->1.
        # The local sphere criterion here is verified independently in live_geometry.
        # Keep the open three-hop alternative even if its closure fails.
        if (u!=1 and v!=0) or other=='loose':
            d=new(40,20);edges.append((x,d,sqrt(2)));rearrange.append(d)
    if other=='all_second':
        # Two cuts on opposite halves with different role pairs. Include
        # every such state. Either old edge can close from that state.
        # No new matching of these four ports preserves the frame.
        cross=0
        for a in one:
            if a==seam:continue
            for b in one:
                if b<a or b==seam:continue
                if a==b:
                    if mult[a]>1:
                        edges.append((a,new(38,20),sqrt(2*(mult[a]-1))))
                        cross+=mult[a]*(mult[a]-1)
                else:
                    t=new(38,20)
                    edges.extend([(a,t,sqrt(mult[b])),(b,t,sqrt(mult[a]))])
                    cross+=2*mult[a]*mult[b]
        assert cross==342
    offs=count
    # Five rooted copies span the 40 choices of a single old opening.
    # The empty state of each such copy IS the old one-cut state.
    rest=A[1:,1:]
    for b,a in enumerate(one):
        offset=offs+b*(m-1)
        for dst,t in zip(A[0].indices,A[0].data):
            edges.append((a,offset+dst-1,t))
        up.append(offset+full-1)
        groups.append((int(a),int(mult[a]*(1 if a==seam else 2))))
    assert sum(c for a,c in groups)==40
    E=np.r_[19+lev,[a for a,b in extra],np.tile(39+lev[1:],5)]
    S=np.r_[10+occ,[b for a,b in extra],np.tile(20+occ[1:],5)]
    dim=len(E)
    # Block sparse multiplication uses one copy of the common interior operator.
    L=L+L.T;rest=rest+rest.T
    lft,rgt,strength=map(np.array,zip(*edges))
    def apply(v):
        out=np.zeros_like(v)
        out[:m]=L@v[:m]
        Q=v[offs:].reshape(5,-1).T
        out[offs:].reshape(5,-1)[:]=(rest@Q).T
        np.add.at(out,lft,strength*v[rgt]);np.add.at(out,rgt,strength*v[lft])
        return out
    idx=np.array([full,*rearrange,*up,down])
    assert np.array_equal(np.sort(idx),np.flatnonzero(E==S*2))
    initial=np.zeros(dim);initial[full]=1
    assert abs(np.linalg.norm(apply(initial))**2-40)<1e-10
    assert np.array_equal(E[idx],2*S[idx])
    if other=='all_second' and r==1.:
        t=apply(apply(initial))
        assert abs(t[E==38]@t[E==38]-779*4)<1e-8
        assert abs(t[E==40]@t[E==40]-40**2-80)<1e-8
    return apply,initial,idx,E,S,len(rearrange),L,rest,edges,groups
def coeff(x,k):
    # Chebyshev expansion of exp(-ix lambda), even terms are real,
    # odd terms imaginary. Store one real number for each parity.
    M=2*(k+1)
    t=np.cos(pi*(np.arange(M)+.5)/M)
    P=np.outer(x,t)
    a=dct(np.cos(P),type=2,axis=1)[:,:k+1]/M
    a[:,1::2]=-dct(np.sin(P),type=2,axis=1)[:,1:k+1:2]/M
    a[:,0]*=.5
    assert abs(a[:,-6:]).max()<1e-11
    return a
def evolve(cap,r,other='strict',maxt=4,steps=2048):
    apply,initial,idx,E,S,R,L,A,edges,groups=construct(cap,r,other)
    v=np.ones(len(E))
    for _ in range(12):
        v=apply(v)+v;v=v/max(v)+1e-10
    scale=(apply(v)/v).max()*1.00001
    t=np.linspace(0,maxt*pi,steps+1)
    k=int(scale*t[-1]+15*(scale*t[-1])**(1/3)+30)
    alpha=coeff(t*scale,k)
    u=np.zeros_like(v);v=initial.copy()
    end=np.empty((k+1,len(idx)))
    samples=[int(steps/(2*maxt)),steps//2,steps]
    state=np.zeros((len(samples),len(E)))
    for b in range(k+1):
        end[b]=v[idx]
        for a,h in enumerate(samples):state[a]+=alpha[h,b]*v
        u,v=v,(1 if b==0 else 2)/scale*apply(v)-u
    # Bipartite graph. All complete webs have even bond count.
    assert abs(end[1::2]).max()==0
    p=(alpha@end)**2
    err=abs((state**2).sum(1)-1).max()
    assert err<1e-9 and abs(p[samples]-state[:,idx]**2).max()<1e-10
    assert abs(p- (alpha[:,:-16]@end[:-16])**2).max()<1.e-10
    z=np.column_stack([p[:,0],p[:,1:R+1].sum(1),p[:,1+R:-1].sum(1),p[:,-1],1-p.sum(1)])
    assert z.min()>-1e-10
    # Leading coefficient from all shortest ordered histories, independently
    # checked against repeated multiplication before forming a probability.
    f=initial.copy()
    for n in range(1,23):f=apply(f)/n
    leading=[float(sum(f[idx[1+R:-1]]**2)),float(f[idx[-1]]**2)]
    print('cap',cap,'r',r,other,'dim',len(v),'norm',err,'Cheb',k,'leading up/down',leading,flush=True)
    return t,z,state**2@E,state**2@S,leading,err,len(v)
def run(prefix,all_second=False):
    with open(prefix+'_scores.csv','x',newline='') as f,open(prefix+'_series.csv','x',newline='') as q,open(prefix+'_snapshots.csv','x',newline='') as s:
        w=csv.writer(f);g=csv.writer(q);h=csv.writer(s)
        hd='same swap larger smaller unfinished'.split()
        w.writerow(['cap','recruit','closure','states','window',*hd,'mean_closed_N','up_leading','down_leading','norm_error','grid_diff'])
        g.writerow(['cap','recruit','closure','gt',*hd])
        h.writerow(['cap','recruit','closure','gt_pi','bonds','active_cells'])
        cases=[(10,1,'strict'),(12,1,'strict'),(50,1,'strict'),(50,.5,'strict'),(50,2,'strict'),(50,1,'loose'),(8,1,'strict')]
        if all_second:cases=[(cap,r,'all_second') for cap,r,t in cases if t=='strict']
        for cap,r,other in cases:
            t,z,b,n,l,e,d=evolve(cap,r,other)
            for label,p in [('early',z[:1025]),('late',z[1024:])]:
                y=simpson(p,axis=0)/1024
                diff=abs(y-simpson(p[::2],axis=0)/512).max()
                assert diff<1e-6
                Nbar=20+10*(y[2]-y[3])/sum(y[:4])
                print(label,y,'N',Nbar,flush=True)
                w.writerow([cap,r,other,d,label,*y,Nbar,*l,e,diff])
            g.writerows([cap,r,other,x,*y] for x,y in zip(t,z))
            h.writerows([cap,r,other,x,a,c] for x,a,c in zip([.5,2,4],b,n))
            for file in f,q,s:file.flush()
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--prefix',required=True)
    a.add_argument('--all-second',action='store_true');args=a.parse_args()
    run(args.prefix,args.all_second)
