import os,re,gzip,glob,numpy as np,time,gc
from collections import deque
H=os.path.expanduser('~/mnt/');L=H+'large_volume_2026-12-08/runs/'
def from_npz(p):
    z=np.load(p);return z['v'][:,1],z['p'][:,1:6]
def from_json(p):
    s=gzip.open(p,'rt').read();a=s.index('"vtime"');i=s.index('"pent"');j=s.index('"nbr"')
    v=np.array(re.findall(r'"(\d+)": ?(\d+)',s[a+8:i]),dtype=np.int64);b=re.sub(r'"\d+": ?\[','[',s[i+6:j]);del s
    q=np.array(re.findall(r'\d+',b),dtype=np.int64).reshape(-1,5);o=np.argsort(v[:,0]);k=v[o,0];return v[o,1],np.searchsorted(k,q)
def slices(t,q,top):
    T=t[q];S={}
    for col in range(5):
        r=np.delete(np.arange(5),col);ok=(T[:,r]==T[:,r[:1]]).all(1)&(T[:,col]!=T[:,r[0]])
        for tt,x in zip(T[ok][:,r[0]],np.sort(q[ok][:,r],1)):S.setdefault(int(tt),set()).add(tuple(x))
    return sorted(S.items(),key=lambda x:-len(x[1]))[:top]
def graph(tets):
    tets=list(tets);F={}
    for i,x in enumerate(tets):
        for k in range(4):F.setdefault(x[:k]+x[k+1:],[]).append(i)
    N=[[] for _ in tets]
    for a in F.values():
        if len(a)!=2:return None
        N[a[0]].append(a[1]);N[a[1]].append(a[0])
    return N
def order(N,s):
    d=[-1]*len(N);d[s]=0;o=[s];
    for u in o:
        for w in N[u]:
            if d[w]<0:d[w]=d[u]+1;o.append(w)
    return o,d
def mincut(N,A,B,cap=10**9):
    n=len(N);side=np.zeros(n,int);side[A]=1;side[B]=2;f={};flow=0
    while True:
        par=[-2]*n;Q=deque()
        for a in A:par[a]=-1;Q.append(a)
        end=-1
        while Q:
            u=Q.popleft()
            for w in N[u]:
                if par[w]==-2 and f.get((u,w),0)<N[u].count(w):
                    par[w]=u
                    if side[w]==2:end=w;break
                    Q.append(w)
            if end>=0:break
        if end<0:return flow
        w=end
        while par[w]!=-1:u=par[w];f[u,w]=f.get((u,w),0)+1;f[w,u]=f.get((w,u),0)-1;w=u
        flow+=1
def smooth(n,frac):
    V=n*2**.5/12;R=(V/(2*np.pi**2))**(1/3);lo,hi=0,np.pi
    for _ in range(60):
        m=(lo+hi)/2
        if (m-np.sin(m)*np.cos(m))/np.pi<frac:lo=m
        else:hi=m
    return 4*np.pi*R*R*np.sin(lo)**2/(3**.5/4)
rng=np.random.default_rng(5)
def study(lab,web,top=6,starts=3,frac=.3):
    t,q=web;out=[]
    for tt,S in slices(t,q,top):
        N=graph(S);n=len(S)
        if N is None:print('bad slice',tt);continue
        for _ in range(starts):
            o,d=order(N,int(rng.integers(n)));o2,_=order(N,o[-1]);m=int(frac*n);A=o2[:m]
            inA=np.zeros(n,bool);inA[A]=True;far,_=order(N,o2[-1]);B=[x for x in far if not inA[x]][:m]
            out.append((n,mincut(N,A,B)/smooth(n,frac)))
    a=np.array(out);print('%-22s slices of %4d to %4d tetrahedra | z %.3f +- %.3f'%(lab,a[:,0].min(),a[:,0].max(),a[:,1].mean(),a[:,1].std()/len(a)**.5),flush=True);return a[:,1].mean()
if __name__=='__main__':
    T0=time.time()
    n=[[0,2,3,1]]
    study('r=5 16k web 2',from_npz(H+'ordinary5_Fresh16kFrozen01/measurement/block_00200000/1.npz'))
    study('r=5 32k web 1',from_npz(H+'ordinary5_Grown32k01/measurement/block_00200000/0.npz'))
    study('r=5 32k web 2',from_npz(H+'ordinary5_Grown32k01/measurement/block_00200000/1.npz'))
    study('r=5 64k C40 start',from_npz(H+'exchange5_O50k01R1/block_00012700/1.npz'))
    study('r=5 64k C15 start',from_npz(H+'exchange5_O50k01R1/block_00012700/3.npz'));print('%.0fs'%(time.time()-T0))
    for r in('M64','R64'):
        f=sorted(os.listdir(L+r+'/snapshots'),key=lambda n:int(re.findall(r'\d+',n)[0]))[-1];study('r=3 64k '+r,from_json(L+r+'/snapshots/'+f));gc.collect()
    print('%.0fs'%(time.time()-T0))
