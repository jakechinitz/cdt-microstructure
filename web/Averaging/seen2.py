exec(open('seen.py').read().split("print('patch m |")[0])
R=[];S=[]
for m,L in ((2,12),(3,14),(4,16),(6,20),(8,22),(12,28),(16,34)):
    H,v=test(L,m);R.append((m,-H[0,0]/v,H[1,1]/v));print('  births %d (box %d): along %.4f across %.4f  %.0fs'%(m,L,*R[-1][1:],time.time()-t0),flush=True)
for m,L in ((2,12),(4,16),(8,22),(16,34)):
    H,v=test(L,m,'slide');S.append((m,H[0,1]/v,H[0,0]/v,H[1,1]/v));print('  slides %d: shear %.4f, should vanish: %.4f %.4f  %.0fs'%(m,*S[-1][1:],time.time()-t0),flush=True)
R=np.array(R);S=np.array(S)
def fit(m,y,nm):
    A=np.c_[np.ones(len(m)),1/m,np.log(m)/m];c=np.linalg.lstsq(A,y,rcond=None)[0];c2=np.linalg.lstsq(A[:-2],y[:-2],rcond=None)[0] if len(m)>5 else None
    print(nm,'limit %.3f'%c[0],'worst misfit %.4f'%abs(A@c-y).max(),'' if c2 is None else '| from the smaller patches only: limit %.3f, foretells m 16: %.4f true %.4f'%(c2[0],A[-1]@c2,y[-1]))
fit(R[1:,0],R[1:,1],'along');fit(R[1:,0],R[1:,2],'across');fit(S[:,0],S[:,1],'slide shear');fit(S[:,0],S[:,2],'slide extra 1');fit(S[:,0],S[:,3],'slide extra 2')
