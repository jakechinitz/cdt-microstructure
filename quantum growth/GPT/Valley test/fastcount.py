"""Second count using a bit mask for each local component and memoised Boolean constraints."""
from complete import *
from functools import lru_cache
def count(g,c,n,fix):
    @lru_cache(None)
    def rec(eq,need):
        size=sum(len(a)+len(b) for a,b in eq)
        if not size and not need:return 1
        # Not used for weighted integration. Eliminate exact-one and equal-pair conditions.
        return None
    bits={i:1<<k for k,i in enumerate(sorted(g))}
    m=lambda x:sum(bits[i] for i in x&g)
    eq=[(m(a),m(b),int(bool(b&fix))-int(bool(a&fix))) if b!=None else (m(a),0,1-int(bool(a&fix))) for a,b in c]
    at=[m(a) for a in n]
    U=(1<<len(g))-1
    def branch(on,off):
        while True:
            size=on|off
            for a,b,v in eq:
                if (on&a).bit_count()>1 or (on&b).bit_count()>1:return 0
                if on&a:off|=a&~on
                if on&b:off|=b&~on
                h=a&~off;l=b&~off
                if v==1:off|=b
                if v==-1:off|=a
                if v==1 or (v==0 and on&b):
                    if not h:return 0
                    if h.bit_count()==1:on|=h
                if v==-1 or (v==0 and on&a):
                    if not l:return 0
                    if l.bit_count()==1:on|=l
                if not l and v==0:off|=a
                if not h and v==0:off|=b
            for a in at:
                if not a&~off:return 0
                if (a&~off).bit_count()==1:on|=a&~off
            if on&off:return 0
            if size==on|off:break
        left=U&~(on|off)
        if not left:return 1
        bit=left&-left
        return branch(on|bit,off)+branch(on,off|bit)
    return branch(0,0)
if __name__=='__main__':
    for code in sys.argv[1:]:
        w,Q,r=data(code+'_3.4')
        C=candidates(w,Q)
        clauses,needed,fix,dead,U=wallfilter(w,Q,C)
        groups=components(clauses,needed,fix,dead,U)
        print(code,'sizes',[len(g) for g,c,n in groups],flush=True)
        for g,c,n in groups:print('count',count(g,c,n,fix),flush=True)
