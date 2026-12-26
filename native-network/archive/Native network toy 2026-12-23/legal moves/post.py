import sys;fn=sys.argv[1];sys.argv=['x'];sys.path.insert(0,'/tmp/mv')
import verify as V
from verify import PERM
L=open(fn).read().split('\n');s={}
for l in L[1:]:
    if l:q=list(map(int,l.split()));s[q[0],q[1]]=(q[2],PERM.index(tuple(q[3:7])))
r=V.analyse(s);print("  recount",fn,"torn",r['torn'],"tunnels",r['tunnels'],"neighbours distinct",r['four_distinct_neighbours'],"loops",r['loops'])
