from run import *
from itertools import combinations
from scipy.sparse.csgraph import breadth_first_order
@njit
def candidates(f,ij,x):
    # Enumerate in reversed vertex order to start at the other end of each candidate.
    found=[]
    for i in range(len(f)):
        j=i+1
        abc=f[i]>>np.uint64(16)
        while j<len(f) and (f[j]>>np.uint64(16))==abc:
            e=f[j]&np.uint64(65535)
            j+=1
            if e==x[ij[i,0]//5,4] or e==x[ij[i,1]//5,4]:continue
            a=f[i]>>np.uint64(48)
            b=(f[i]>>np.uint64(32))&np.uint64(65535)
            c=(f[i]>>np.uint64(16))&np.uint64(65535)
            d=f[i]&np.uint64(65535)
            de=d*np.uint64(65536)+e
            r=findkey(f,(a<<np.uint64(48))+(b<<np.uint64(32))+de)
            if r<0:continue
            s=findkey(f,(a<<np.uint64(48))+(c<<np.uint64(32))+de)
            if s<0:continue
            p=findkey(f,(b<<np.uint64(48))+(c<<np.uint64(32))+de)
            if p>=0:found.append((i,j-1,r,s,p))
    return found

@njit
def integrate(order,parent,nb,marks):
    z=np.zeros(len(nb),np.uint64)
    for y in order[1:]:
        for k in range(5):
            if nb[y,k]==parent[y]:
                z[y]=z[parent[y]]^marks[y,k]
                break
    for y in range(len(nb)):
        for k in range(5):
            if z[y]^z[nb[y,k]]!=marks[y,k]: raise ValueError('not an exact cut')
    return z

def inspect(v,x):
    xx,base,k,hi,f,ij,nb,G=graph(v,x);n=len(x)
    # Reverse the vertex IDs before enumeration to audit the other end of the order.
    perm=(65535-xx[:,::-1]).copy()
    keys=np.empty((n,5),np.uint64)
    for j in range(5):
        a,b,c,d=(perm[:,i].astype(np.uint64) for i in range(5) if i!=4-j)
        keys[:,j]=(a<<48)|(b<<32)|(c<<16)|d
    ordered=np.argsort(keys.ravel())
    ij=ordered.reshape(-1,2)
    revkeys=keys.ravel()[ordered[::2]]
    ids=candidates(revkeys,ij,perm)
    order,par=breadth_first_order(G,0)
    seam=np.abs(base[:,None]-base[nb])>1
    assert seam.sum()>0
    values=[]
    for first in range(0,len(ids),63):
        chunk=ids[first:first+63]
        mask=seam.astype(np.uint64)*np.uint64((1<<len(chunk))-1)
        for j,faces in enumerate(chunk):
            mask.ravel()[ij[list(faces)].ravel()]^=np.uint64(1<<j)
        labels=integrate(order,par,nb,mask)
        for j in range(len(chunk)):
            values.append(int.from_bytes(np.packbits((labels>>j)&1).tobytes(),'little'))
    best=0;best_pair=None
    for a,b in combinations(range(len(values)),2):
        c=(values[a]^values[b]).bit_count()
        if min(c,n-c)>best:best=min(c,n-c);best_pair=(a,b)
    if best_pair is not None:
        a,b=best_pair
        side=np.unpackbits(np.frombuffer((values[a]^values[b]).to_bytes((n+7)//8,'little'),np.uint8))[:n]
        assert (side[:,None]!=side[nb]).sum()==2*len(set(ids[a])^set(ids[b]))
    return len(ids),best,n
if __name__=='__main__':
    rows=[]
    for i,r in saved().iterrows():
        count,best,n=inspect(*read(r.path))
        rows.append(dict(id=i,branch=r.branch,step=r.step,n=n,temporal=count,best=best,share=best/n))
        print(i,count,round(best/n,4),flush=True)
    pd.DataFrame(rows).to_csv(out/'pairs.csv',mode='x',index=False)
