import sys,itertools
files=sys.argv[1:];sys.argv=['x'];sys.path.insert(0,'/tmp/mv')
import verify as V
from verify import PERM,INV,M
def load(fn):
    s={}
    for l in open(fn).read().split('\n')[1:]:
        if l:q=list(map(int,l.split()));s[q[0],q[1]]=(q[2],PERM.index(tuple(q[3:7])))
    return s
def pts(s):
    n=len(s)//4;f=list(range(20*n))
    def fnd(x):
        while f[x]!=x: f[x]=f[f[x]];x=f[x]
        return x
    for (a,r),(b,g) in s.items():
        G=PERM[g];q=G[r]
        for i in range(4):
            if i!=r: f[fnd(10*a+i)]=fnd(10*(n+b)+M[q][G[i]]);f[fnd(10*a+M[r][i])]=fnd(10*(n+b)+G[i])
    return sum(len({fnd(10*c+i) for i in range(10)})<10 for c in range(2*n)),len({fnd(x) for x in range(20*n)})
def quick(s): # loops, points
    n=len(s)//4;back={(b,PERM[g][p]):(a,p) for (a,p),(b,g) in s.items()};seen=set();H={}
    for c in range(2*n):
        for st in itertools.permutations(range(4),3):
            x=(c,)+st;ln=0
            if x in seen: continue
            while x not in seen:
                seen.add(x);c0,i,pv,l=x;r=6-i-pv-l;ln+=1
                if c0<n: b,g=s[c0,r];G=PERM[g];x=(n+b,G[r],G[i],G[l])
                else: a,p=back[c0-n,r];G=INV[s[a,p][1]];x=(a,p,G[i],G[l])
            H[ln]=H.get(ln,0)+1
    return n,{k:v//2 for k,v in sorted(H.items())}
if __name__=='__main__':
    for fn in files:
        s=load(fn);n,H=quick(s);pin,Vn=pts(s);E=sum(H.values());torn=Vn!=E-2*n
        t=None if torn else V.analyse(s)
        print(fn,'cells',2*n,'extra loops',E-4*n,H,'TORN' if torn else 'untorn','| pinched cells',pin,'| tunnels',t and t['tunnels'],'| distinct',t and t['four_distinct_neighbours'],flush=True)
