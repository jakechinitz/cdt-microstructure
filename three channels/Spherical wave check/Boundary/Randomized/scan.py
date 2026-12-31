from random_start import *
from collections import defaultdict,Counter
def collect(data):
    h,X,P=data
    times=dict(X.tolist());T=X[P[:,1:6],0].tolist()
    st=defaultdict(list);allE=set()
    for cell in T:
        for a,b in combinations(cell,2):
            allE.add((a,b))
            if times[a] and times[b]==times[a]:
                st[a,b].append(tuple(z for z in cell if z!=a and z!=b))
    cnt=Counter();possible=[]
    for (a,b),L in st.items():
        k=times[a]
        pts=sorted(set(z for r in L for z in r if times[z]==k))
        cnt[len(pts)]+=1
        if len(pts)!=4:continue
        for c,d in combinations(pts,2):
            if (c,d) in allE:continue
            if any(c in row and d in row for row in L):continue
            f={tuple(i for i in row if i!=c) for row in L if c in row}
            g={tuple(i for i in row if i!=d) for row in L if d in row}
            if len(f)*2==len(L) and f==g:possible.append((a,b,c,d))
    return dict(edges=len(st),degree=sorted(cnt.items()),direct=len(possible),eligible=[len(set(t[:2] for t in possible)),len(set(t[2:] for t in possible))])
def endpoint(i,k):
    f=base/'pilot'/str(i)/f's{k:02d}.npz'
    assert sha(f)==json.loads(f.with_suffix('.json').read_bytes())['sha']
    with np.load(f) as z:return tuple(z[key].copy() for key in 'hvp')
if __name__=='__main__':
    job=guard.limit();rows=[]
    for i in range(6):
        for k in ([0,1,15] if i==0 else [15]):
            x=collect(endpoint(i,k))
            print(i,k,x['edges'],x['degree'][:4],x['direct'],x['eligible'],flush=True)
            rows.append([i,k,x])
    put(here0/'scan.json',rows)
