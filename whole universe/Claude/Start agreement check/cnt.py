import sys;from look import *
for f in sys.argv[1:]:
    F=list(frames(f));F=F[len(F)//2:];F=F[::max(1,len(F)//20)];T=[];Ds=set()
    for _,a in F:
        n=len(a);K=a[:,:5];sg={}
        for c in range(n):
            for (i,j),s in zip(PR,a[c,5:]):sg[K[c][i],K[c][j]]=s;sg[K[c][j],K[c][i]]=-s
        T.append(len({u for c in range(n) for u in K[c] if all(sg[u,x]==0 for x in K[c] if x!=u)}))
        if len(T)==1:Ds.add(layers(a)[0])
    print(f,'layers',Ds,'touching points mean %.1f var %.1f'%(np.mean(T),np.var(T)),T)
