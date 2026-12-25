# can the ten pocket cells be split into five connected pairs? and the two neighbours?
L=[list(map(int,l.split())) for l in open('/tmp/irr/pk.txt') if l.strip()];E={(r[0],r[2]) for r in L[1:]};n=1+max(max(e) for e in E);cnt=0
def go(left,ps):
    global cnt
    if not left: cnt+=1;(cnt==1 and print('one pairing',ps));return
    a=min(left)
    for b in left:
        if b!=a and ((a,b) in E or (b,a) in E): go(left-{a,b},ps+[(a,b)])
go(frozenset((k,c) for k in (0,1) for c in range(n)) if 0 else frozenset(range(10)),[]) if n==10 else None
# A cells and B cells numbered separately (0-4 and 0-4)
E2={(('A',r[0]),('B',r[2])) for r in L[1:]};V=frozenset(x for e in E2 for x in e)
def go2(left,ps):
    global cnt
    if not left: cnt+=1;(cnt==1 and print('one pairing',ps));return
    a=min(left)
    for b in left:
        if (a,b) in E2 or (b,a) in E2: go2(left-{a,b},ps+[(a,b)])
print('cells in pocket',len(V),'inner faces',len(L)-1);go2(V,[]);print('ways to pair all ten:',cnt)
