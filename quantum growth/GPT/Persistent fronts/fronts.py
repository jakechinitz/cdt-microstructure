"""Generate every order ideal of the nonnegative orthant through a total event cutoff."""
from motif import *
import scipy.sparse as sp,sys,time
from array import array
def generate(d,N):
    # A point x necessarily brings product(x_i+1) events, so these addresses suffice.
    def pts(n,d):
        if d==0:
            yield ()
        else:
            for i in range(n):
                for p in pts(n//(i+1),d-1):yield (i,)+p
    pts_=sorted(pts(N,d),key=sum)
    ids={p:i for i,p in enumerate(pts_)}
    pre=[];nxt=[[] for _ in ids]
    for i,x in enumerate(pts_):
        v=0
        for j,h in enumerate(x):
            if h:
                k=ids[x[:j]+(h-1,)+x[j+1:]]
                v|=1<<k
                nxt[k].append(i)
        pre.append(v)
    # Incremental state variables. First direction in 4D is pile depth.
    dx=[]
    for i,x in enumerate(pts_):
        j=pre[i].bit_count()
        side=sum(q>0 for q in x[-3:])
        dx.append([min(d,3)-side,d-j,inc[side],sum(x),int(0 not in x),int(d==4 and x[0]>0)])
    current={0:(0,1)}
    meta=[(0,0,0,0.,0,0,0)]
    edges=array('i')
    pointers=array('i',[0])
    counts=[1]
    for level in range(N):
        new={}
        for mask,(i,moves) in current.items():
            available=moves
            while available:
                bit=available&-available
                available-=bit
                h=mask|bit
                if h not in new:
                    site=bit.bit_length()-1
                    choices=moves^bit
                    for z in nxt[site]:
                        if (pre[z]&h)==pre[z]:choices|=1<<z
                    new[h]=(len(meta),choices)
                    b,a,c,r,l,p=dx[site]
                    _,B,A,C,R,L,P=meta[i]
                    meta.append((level+1,B+b,A+a,C+c,max(R,r),L+l,P+p))
                edges.append(new[h][0])
            pointers.append(len(edges))
        counts.append(len(new))
        current=new
        print('level',level+1,len(new),'states',len(meta),'edges',len(edges),flush=True)
    pointers.extend([len(edges)]*len(current))
    return np.array(meta),np.frombuffer(edges,dtype=np.int32),np.frombuffer(pointers,dtype=np.int32),counts
if __name__=='__main__':
    d,N=map(int,sys.argv[1:])
    start=time.time()
    with open('front%d_%d.npz'%(d,N),'xb') as f:
        m,e,p,c=generate(d,N)
        np.savez(f,m=m,e=e,p=p,c=c)
    print('seconds',time.time()-start)
