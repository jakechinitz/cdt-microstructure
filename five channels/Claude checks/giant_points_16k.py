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
for j in(0,1):
    print('WEB',j+1,'overlap of points between checkpoints: 4k %.2f 20k %.2f 80k %.2f'%tuple(np.mean([len(O[j][T[i]].keys()&O[j][T[i+k]].keys())/len(O[j][T[i]]) for i in range(len(T)-k)]) for k in(1,5,20)))
    def surv(k,top):return np.mean([np.mean([x in O[j][T[i+k]] for x in sorted(O[j][T[i]],key=O[j][T[i]].get)[-top:]]) for i in range(len(T)-k)])
    print('  top-30 points still present after 4k,20k,40k,80k: %.2f %.2f %.2f %.2f'%(surv(1,30),surv(5,30),surv(10,30),surv(20,30)))
    best=sorted({x for t in T for x in sorted(O[j][t],key=O[j][t].get)[-3:]},key=lambda x:-sum(O[j][t].get(x,0) for t in T))[:12]
    print('  times (k):   ',' '.join('%4d'%(t/1000) for t in T[::4]))
    if j==0:print('  hump A share:',' '.join('%4.0f'%(100*s[0]) for s in SH[::4]))
    for x in best:print('  layer %2d order'%(SL[j][x]%40),' '.join('%4d'%O[j][t].get(x,0) for t in T[::4]))
# lead-lag: hump share vs share of top points
a=np.array([s[0] for s in SH]);top=[]
for t,(s,g1,g2) in zip(T,SH):
    o=O[0][t];A=sorted([c for x,c in o.items() if g1<=SL[0][x]%40<g2])[-10:];B=sorted([c for x,c in o.items() if not g1<=SL[0][x]%40<g2])[-10:];top.append(sum(A)/(sum(A)+sum(B)))
top=np.array(top);print('A share of giants',' '.join('%.0f'%(100*x) for x in top[::4]))
d1=np.diff(a);d2=np.diff(top)
for L in(-3,-2,-1,0,1,2,3):
    x=d1[max(0,L):len(d1)+min(0,L)];y=d2[max(0,-L):len(d2)+min(0,-L)];print('  corr share change with giants change %+dk earlier: %.2f'%(4*L,np.corrcoef(x,y)[0,1]),end=';')
