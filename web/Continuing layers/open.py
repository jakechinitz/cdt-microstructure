from cont import *
for S,R in ((3,3.1),(4,3.15)):
    try: go('OPENING to tick %d'%S,[c for c in itertools.product(range(S+1),repeat=3) if sum(c)<=S],R=R)
    except Exception as x: print('failed',S,type(x).__name__)
# a layer that opens, then runs on as a ribbon of its full width: does the gain stay?
C=[c for c in itertools.product(range(8),repeat=3) if max(c)-min(c)<=2 and sum(c)<=10]
try: go('OPENS TO WIDTH 2 AND RUNS ON',C,R=3.05)
except Exception as x: print('failed',type(x).__name__)
