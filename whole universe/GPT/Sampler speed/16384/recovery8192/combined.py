"""Screen over-limit patch unions at sub-limit centres. Necessary conditions only."""
from history import *
def combined(a):
 ids,ix=np.unique(a[:,:5],return_inverse=True)
 v=ix.reshape(-1,5);n=len(ids);O=np.bincount(v.ravel())
 if max(O)<513:return 0,0,0,0
 d=np.full((n,n),9,np.int8)
 pos=np.zeros_like(v,bool);neg=np.zeros_like(v,bool)
 for j,(r,s) in enumerate(combinations(range(5),2)):
    x,y=v[:,r],v[:,s];z=a[:,j+5]
    d[x,y]=z;d[y,x]=-z
    pos[:,r]|=z>0;neg[:,r]|=z<0;pos[:,s]|=z<0;neg[:,s]|=z>0
 neutral=np.bincount(v[~(pos|neg)],minlength=n)
 # Each spatial tetrahedron is shared by two simplices. Each has one apex.
 inc=np.zeros(n,int)
 for sign in (pos,neg):
    take=sign.sum(1)==1
    inc+=np.bincount(v[take][~sign[take]],minlength=n)
 assert (inc%2==0).all()
 split=(O<1024)&(O+inc//2>1024)
 b=c=0
 for h in (-1,1):
    X=np.where((O<1024)&((d==h).sum(1)==1))[0]
    Y=np.argmax(d[X]==h,axis=1)
    for x,y in zip(X,Y):
        if O[y]>=1024 or O[x]+O[y]<=1024:continue
        b+=1
        if np.all(d[x,np.flatnonzero((d[y]==-h)&(np.arange(n)!=x))]==0):c+=1
 return int(sum(split)),int(sum(split&(neutral>0))),b,c
if __name__=='__main__':
 data=[]
 for path in sorted(old.glob("block_*.json")):
    r=json.loads(path.read_text())
    for sw,a in frames([old/r['dir']/('next_%07d.bin'%r['start'])]):
        data.append([sw,*combined(a)])
 print('frames, potential large splits before/after neutral check, potential large merges before/after common-neighbour check',len(data),np.sum(data,axis=0)[1:])
 save(home/'combined.json',json.dumps(data).encode())
