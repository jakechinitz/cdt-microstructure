import sys
src=open('/tmp/begin/past.py').read().split("s0=load(")[0];exec(src)
def al(x,y): return [h for h in range(12) if PERM[h][x]==y]
def swapto(s,a,p,a2,p2,k1,k2):
    t=dict(s);b,g=s[a,p];b2,g2=s[a2,p2];t[a,p]=(b2,al(p,PERM[g2][p2])[k1]);t[a2,p2]=(b,al(p2,PERM[g][p])[k2]);return t
def nloops(s):
    n=len(s)//4;X=np.zeros(48*n,int);
    back={(b,PERM[g][p]):(a,p) for (a,p),(b,g) in s.items()};seen=bytearray(2*n*64);k=0
    for c in range(2*n):
        for i,pv,l in T3:
            x=c*64+i*16+pv*4+l
            if seen[x]: continue
            k+=1;cc,ii,vv,ll=c,i,pv,l
            while not seen[cc*64+ii*16+vv*4+ll]:
                seen[cc*64+ii*16+vv*4+ll]=1;r=6-ii-vv-ll
                if cc<n: b,g=s[cc,r];G=PERM[g];cc,ii,vv,ll=n+b,G[r],G[ii],G[ll]
                else: a,p=back[cc-n,r];G=INV[s[a,p][1]];cc,ii,vv,ll=a,p,G[ii],G[ll]
    return k//2
T3=[t for t in itertools.permutations(range(4),3)]
def legal(s): # rule (i)
    n=len(s)//4;B={}
    for a in range(n):
        q=[s[a,p][0] for p in range(4)]
        if len(set(q))<4: return False
    P,_=points(s);
    for c in range(n):
        for k in (0,1):
            if len({P[k,c,i] for i in range(10)})<10: return False
    return len(set(P.values()))==nloops(s)-2*n
def arcset(s): return {m for m in moves(s)}
def allsw(s,only=None):
    K=sorted(s);out=[]
    for x,(a,p) in enumerate(K):
        for (a2,p2) in K[x+1:]:
            if only and not ({(a,p),(a2,p2)}&only): continue
            if a==a2 or s[a,p][0]==s[a2,p2][0]: continue
            for k1 in range(3):
                for k2 in range(3):
                    z=swapto(s,a,p,a2,p2,k1,k2)
                    if legal(z): out.append(((a,p,a2,p2,k1,k2),z))
    return out
