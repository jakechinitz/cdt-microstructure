# do B1-B4 alone force the sheet structure? smallest cases, all possibilities
import itertools
def law(m,r):
    from math import comb
    return 2*sum(comb(m-1,i) for i in range(r))
def run(m,r):
    full=(1<<m)-1;pairs=[(x,full^x) for x in range(1<<(m-1))]
    subs=list(itertools.combinations(range(m),r+1));L=law(m,r)
    # choose which pairs are absent; every (r+1)-set must miss a pattern
    need=(1<<(m-1))-L//2;good=0;bad=0;less=0
    for miss in itertools.combinations(range(len(pairs)),need):
        S=set(range(1<<m))
        for i in miss:S-=set(pairs[i])
        ok=all(len({tuple(x>>e&1 for e in s) for x in S})<2**(r+1) for s in subs)
        if not ok:continue
        good+=1
        # distance in the web equals number of differing bits?
        import collections
        ok2=True
        for a in S:
            d={a:0};q=collections.deque([a])
            while q:
                x=q.popleft()
                for e in range(m):
                    y=x^(1<<e)
                    if y in S and y not in d:d[y]=d[x]+1;q.append(y)
            if len(d)<len(S) or any(bin(a^b).count('1')!=d[b] for b in S):ok2=False;break
        bad+=not ok2
    # can one do better than the law?
    if need>0:
        for miss in itertools.combinations(range(len(pairs)),need-1):
            S=set(range(1<<m))
            for i in miss:S-=set(pairs[i])
            if all(len({tuple(x>>e&1 for e in s) for x in S})<2**(r+1) for s in subs):less+=1
    print('bits',m,'capacity',r,'cells by law',L,'families of that size:',good,'broken distance:',bad,'families one pair larger:',less)
run(4,3);run(5,4);run(4,2);run(5,3);run(6,5);run(5,2)
