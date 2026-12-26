import sys,collections
from closed import Web,report
w=Web(4,40);u0=w.ids[(0,0,0,8)]
for j in range(4): print(w.birth(u0,j,'up'))
report(w,5,33)
