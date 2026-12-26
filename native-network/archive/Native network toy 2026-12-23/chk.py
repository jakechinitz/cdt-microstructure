import random
L=5;n=L**3
idx=lambda x,y,z:x%L+L*(y%L+L*(z%L))
s=[[0]*n for _ in range(4)]
for a in range(n):
    X,Y,Z=a%L,a//L%L,a//L//L
    s[0][a]=a;s[1][a]=idx(X+1,Y,Z);s[2][a]=idx(X,Y+1,Z);s[3][a]=idx(X,Y,Z+1)
def rings(s):
    v=[[0]*n for _ in range(4)]
    for j in range(4):
        for a in range(n):v[j][s[j][a]]=a
    # walk word i,k,j,i,k,j as port-steps, count closed walks with period bookkeeping; collect ring lengths
    out=[];corners=0
    for tri in((1,2,3),(0,2,3),(0,1,3),(0,1,2)):
        i,k,j=tri;seen=set()
        for a in range(n):
            st=("A",a,0)
            if st in seen: continue
            cur=st;len_=0
            while cur not in seen:
                seen.add(cur);side,c,ph=cur;p=(i,k,j)[ph]
                cur=("B",s[p][c],(ph+1)%3) if side=="A" else ("A",v[p][c],(ph+1)%3);len_+=1
            out.append(len_)
    return out
r=rings(s);print("flat: rings",len(r),"expected",4*n,"lengths",set(r))
for _ in range(3000):
    j=random.randrange(4);a,b=random.sample(range(n),2);s[j][a],s[j][b]=s[j][b],s[j][a]
r=rings(s);print("scrambled: rings",len(r),"share %.3f"%(len(r)/(4*n)),"corners",sum(r),"expected",24*n,"all lengths multiples of 6:",all(x%6==0 for x in r))
