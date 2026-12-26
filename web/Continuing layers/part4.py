import sys
from slv import go
from run import *
L=4;A=(0,[(0,(s+2)//3,(s+1)//3,s//3) for s in range(L)]);B=(1,[((s)//3,0,(s+2)//3,(s+1)//3) for s in range(L)])
W=lambda k,m:(0,[(0,)+c for c in itertools.product(range(7),repeat=3) if max(c)-min(c)<=k and sum(c)<m])
D={'pile':('two short threads piled',[A,A]),'cross':('two short threads, two directions',[A,B]),'rib':('ribbon + thread on it',[W(1,L),A])}
if sys.argv[1]=='wide':
    # thread on the middle of a wide layer: cells at least one step inside
    C=[(0,)+c for c in itertools.product(range(-1,4),repeat=3) if max(c)-min(c)<=3 and -2<=sum(c)<=5]
    test([(0,C)],'wide layer (%d cells)'%len(C),R=3.0);test([(0,C),A],'wide layer + thread on its middle',R=3.0)
else: go(*D[sys.argv[1]],float(sys.argv[2]),tl=60,R=3.3)
