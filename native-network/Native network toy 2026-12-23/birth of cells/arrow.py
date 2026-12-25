# For the listed survivors: carry an arrow of time along every closed path. Does it ever come back reversed? Also size of the region's loops (H1 mod 2).
import re,subprocess
def load(f):
    s={}
    for l in open(f).read().split('\n')[1:]:
        if l: q=list(map(int,l.split())); s[q[0],q[1]]=q[2]
    return s
O,N=load('flat.txt'),load('one.txt')
def flips(S):
    # nodes: (old end)/(new beginning) blocks. Side joints and carry-on joints keep the arrow; a twin joint reverses it.
    par={};
    def find(x):
        p=0
        while par[x][0]!=x: p^=par[x][1];x=par[x][0]
        return x,p
    for w,W in (('o',O),('n',N)):
        for (a,p),b in W.items():
            for k,c in (('A',a),('B',b)): par.setdefault((w,k,c),((w,k,c),0))
    bad=0
    def join(x,y,f):
        nonlocal bad
        (r,p),(q,s)=find(x),find(y)
        if r==q: bad+=(p^s)!=f
        else: par[r]=(q,p^s^f)
    for w,W in (('o',O),('n',N)):
        for (a,p),b in W.items(): join((w,'A',a),(w,'B',b),0)
    for k in 'AB':
        for c in range(64): join(('o',k,c),('n',k,c),0)
    base=bad
    for a,b in enumerate(S): join(('n','A',64+a),('n','B',64+b),1)
    return base,bad
out=subprocess.run(['./fold2'],capture_output=True,text=True).stdout
L=[l for l in out.split('\n') if l.startswith('PASS')]
print(len(L),"survivors examined"); print({flips([int(x.split(':')[0]) for x in l.split()[1:]]) for l in L},"= (paths reversed without twins, with the five twin joints)")
