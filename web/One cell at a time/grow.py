from bend import *
def grow(seed,N,lim,kind='plain'):
    rng=np.random.default_rng(seed);cells=[(0,0,0)];out=[]
    while True:
        w=Web(kind,'mirror',1,cells=cells,R=3.3);P=w.pieces();a,b=w.isok(P);g=w.rad<w.R-2.;ed={q for p in P for q in itertools.combinations(p,2)};mis=sum((min(i,j),max(i,j)) not in ed for (i,f),j in w.out.items() if j is not None and g[i] and w.rad[j]<w.R-1.3)
        mi=max(len(w.pv[i]) for i in np.nonzero(g)[0]);mo=max(len(w.nb[i]) for i in np.nonzero(g)[0]);S=bend(w,P)[:2] if a.all() else (np.nan,np.nan)
        out.append((len(cells),int((~a).sum()),int((~b).sum()),mis,mi,mo,S[0],S[1]))
        if len(cells)>=N or time.time()-t0>lim: break
        nb=sorted({tuple(np.array(c)+np.array(d)) for c in cells for d in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1))}-set(cells));cells=cells+[tuple(int(q) for q in nb[rng.integers(len(nb))])]
    return out,cells
if __name__=='__main__':
    sd=int(sys.argv[1]);o,c=grow(sd,int(sys.argv[2]),float(sys.argv[3]));o=np.array(o,float)
    print('seed %d: 1 to %d cells, one at a time | steps with an impossible piece: imaginary %d real %d of %d (most %d) | outputs not joined, worst %d | most links in %d out %d | bending farthest %.2f'%(sd,o[-1,0],(o[:,1]>0).sum(),(o[:,2]>0).sum(),len(o),o[:,1].max(),o[:,3].max(),o[:,4].max(),o[:,5].max(),np.nanmax(o[:,7])))
    print('   impossible by step',o[:,1].astype(int).tolist());print('   cost by step',np.round(o[:,6],2).tolist(),' %.0fs'%(time.time()-t0))
