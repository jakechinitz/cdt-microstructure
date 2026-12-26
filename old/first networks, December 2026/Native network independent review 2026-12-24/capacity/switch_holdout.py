"""Holdout after finding link pattern at 20 cells.
Predict b1 mod 2 of simultaneous endpoint equals rank of mutual mod-2 linking.
154 ten-cell extensions of 20-cell states. Compare all stored singles plus candidate
multi-contact ones selected by flat transport and direct sphere test.
"""
from switch_link import *
from face_clock_check import getdata
def run():
    pairs=Counter();counts=Counter();sc=Counter();fails=[];wo=Counter()
    for c,sw,_,_ in getdata():
        s=B[c];D=adj(s);W=web(s);link=index(W);src=incidence(W)
        ok=[];old=set()
        for m,j,_ in sw:
            a,b=m[:2],m[2:4];E=switched(s,m);h=flat4(D,E,a,b)
            v,e=meet(src,a,b)
            assert h and v-e==1
            old.add(frozenset((a,b)))
            ok.append(((a,b),{k:z for k,z in E.items() if z!=D[k]},src[0][a]|src[0][b],1))
        for a,b in combinations(sorted(s),2):
            if a[0]==b[0] or frozenset((a,b)) in old:continue
            v,e=meet(src,a,b)
            if v-e<2:continue
            j,H=D[a];k,K=D[b]
            if j==k or any(D[a[0],r][0]==k or D[b[0],r][0]==j for r in range(4)):continue
            for i,l in product(range(3),repeat=2):
                E=switched(s,(*a,*b,i,l))
                if not flat4(D,E,a,b):continue
                st=classify(webD(E));sc[st]+=1
                if st!='sphere':continue
                ok.append(((a,b),{k:z for k,z in E.items() if z!=D[k]},src[0][a]|src[0][b],v-e))
        wo[sum(x[3]>1 for x in ok)]+=1
        for A,X,p,x in ok:counts[x]+=1
        for (A,X,p,x),(B0,Y,q,y) in combinations(ok,2):
            if p&q:continue
            if min(x,y)>1:
                z=link(A,B0);rev=link(B0,A)
                assert list(zip(*rev))==z
                t=rank(z)
            else:t=0
            w=webD(D|X|Y)
            n=h1(w)
            pairs[min(x,y),max(x,y),t,n]+=1
            if n!=t:fails.append((c,A,B0,t,n))
    print('single v-e',counts,'new candidate outcomes',sc,'new per web',wo)
    print('pairs v-e,rank link, H1',pairs)
    print('all',sum(pairs.values()),'mismatches',len(fails),'first examples',fails[:3])
if __name__=='__main__':run()
