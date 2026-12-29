import os,glob,numpy as np
H=os.path.expanduser('~/mnt/')
fs=[(int(p[-8:])-80000,p) for p in sorted(glob.glob(H+'ordinary5_Fresh16k01/discard/block_*')) if int(p[-8:])%4000==0 and int(p[-8:])>=40000]
fs+=[(int(p[-8:]),p) for p in sorted(glob.glob(H+'ordinary5_Fresh16kFrozen01/measurement/block_*')) if int(p[-8:])%4000==0 and int(p[-8:])>0]
O=[{},{}];SL=[{},{}];SH=[];T=[t for t,_ in fs]
for t,p in fs:
    for j in(0,1):
        z=np.load(p+'/%d.npz'%j);v=z['v'];q=z['p'][:,1:6];c=np.bincount(q.ravel(),minlength=len(v))
        O[j][t]=dict(zip(v[:,0].tolist(),c.tolist()));SL[j].update(zip(v[:,0].tolist(),v[:,1].tolist()))
        if j==0:
            s=v[:,1]%40;w=np.bincount(s,weights=c,minlength=40);cc=(np.roll(w,1)+w+np.roll(w,-1));g1=4+cc[4:13].argmin();g2=22+cc[22:36].argmin();SH.append((w[g1:g2].sum()/w.sum(),g1,g2))
print('checkpoints',len(fs),'slices range',min(SL[0].values()),max(SL[0].values()))

def top(j,t,n):return sorted(O[j][t],key=O[j][t].get)[-n:]
for j in(0,1):
    print('web',j+1)
    for k in(5,10,20,30,40,50):
        if k>=len(T):continue
        a=[];b=[];c=[]
        for i in range(len(T)-k):
            u=top(j,T[i],30);v=top(j,T[i+k],30);a.append(np.mean([x in O[j][T[i+k]] for x in u]));b.append(len(set(u)&set(v))/30)
            x=np.array([O[j][T[i]][q] for q in u],float);y=np.array([O[j][T[i+k]].get(q,0) for q in u],float);c.append(y.sum()/x.sum())
        print('  after %3dk: still exist %.0f%%, still in top 30 %.0f%%, connections kept %.0f%% (n %d)'%(4*k,100*np.mean(a),100*np.mean(b),100*np.mean(c),len(a)))
    print('  from first to last (%dk to %dk): exist %.0f%%, in top 30 %.0f%%'%(T[0]//1000,T[-1]//1000,100*np.mean([x in O[j][T[-1]] for x in top(j,T[0],30)]),100*len(set(top(j,T[0],30))&set(top(j,T[-1],30)))/30))
