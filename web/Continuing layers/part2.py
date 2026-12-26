from cont import *
C=[c for c in itertools.product(range(8),repeat=3) if max(c)-min(c)<=2 and sum(c)<=10];th=[((s+2)//3,(s+1)//3,s//3) for s in range(11)]
assert all(c in C for c in th)
go('HOLE: wide layer less one thread',[c for c in C if c not in th],R=3.05)
