from cost2 import *
sd=int(sys.argv[1]);rng=np.random.default_rng(sd);cells=[(0,0,0)];C=[];B=0;F=0
while True:
    w=Web('plain','mirror',1,cells=cells,R=3.3);P=w.pieces();a,b=w.isok(P);S,f,nh=bend2(w,P,cells,0);C.append(S);B+=int((~a).sum()+(~b).sum());F=max(F,f)
    if len(cells)>=20 or time.time()-t0>110: break
    nb=sorted({tuple(np.array(c)+np.array(d)) for c in cells for d in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))}-set(cells));cells=cells+[tuple(int(q) for q in nb[rng.integers(len(nb))])]
C=np.array(C);print('seed %d, 1 to %d cells: impossible pieces in all steps %d | cost %s | largest change in one step %.2f | farthest bend %.2f  %.0fs'%(sd,len(C),B,np.round(C,2).tolist(),abs(np.diff(C)).max(),F,time.time()-t0))
