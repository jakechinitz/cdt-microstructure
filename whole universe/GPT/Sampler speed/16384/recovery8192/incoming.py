"""Extra necessary condition on contact merges into a non-neutral high vertex."""
from history import *
def check_incoming(a):
 ids,ix=np.unique(a[:,:5],return_inverse=True)
 v=ix.reshape(-1,5);n=len(ids);orders=np.bincount(v.ravel())
 d=np.full((n,n),9,np.int8)
 for j,(r,s) in enumerate(combinations(range(5),2)):
    x,y=v[:,r],v[:,s];z=a[:,j+5]
    d[x,y]=z;d[y,x]=-z
 count=remain=0
 for y in np.where(orders>=1024)[0]:
    for h in (-1,1):
        P=np.flatnonzero(d[y]==-h)
        for x in P:
            if np.count_nonzero(d[x]==h)!=1:continue
            count+=1
            if np.all(d[x,P[P!=x]]==0):remain+=1
 return count,remain
if __name__=='__main__':
 H=dict(json.loads((home/'original_high.json').read_text()))
 data=[]
 for path in sorted(old.glob("block_*.json")):
    r=json.loads(path.read_text())
    for sw,a in frames([old/r['dir']/('next_%07d.bin'%r['start'])]):
        if H[sw]:data.append([sw,*check_incoming(a)])
 print('frames, incoming with only(x,h)=y, passing opposite neighbour test',len(data),sum(k for _,k,m in data),sum(m for _,k,m in data),'end',data[-1])
 save(home/'incoming.json',json.dumps(data).encode())
