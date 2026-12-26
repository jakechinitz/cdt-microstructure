src=open('/tmp/face/face.py').read().split("print('A. forced")[0];exec(src)
src2=open('/tmp/begin/past.py').read().split("s0=load(")[0];exec(src2)
import time;t0=time.time();e=load('/tmp/exact/p2x2x3');C={key(e):e};todo=list(C)
os.chdir('/tmp/exact')
while todo and time.time()-t0<100:
    s=C[todo.pop()]
    for m in moves(s):
        z=swp(s,m);d=key(z)
        if d not in C: C[d]=z;todo.append(d)
r=[]
for s in C.values(): M_,q,_,_=inc(s);r.append((abs(q).max()<1e-9,abs(M_.T@q).max()<1e-9))
print('torus 34 cells: webs %d (complete %s), rest by points %d, by faces %d, %.0fs'%(len(C),not todo,sum(x[0] for x in r),sum(x[1] for x in r),time.time()-t0))
