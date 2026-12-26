from heights import *
part,of=int(sys.argv[1]),int(sys.argv[2]);n,TM=4,15;lb=lambda x:tuple(z%n for z in x[:3])+(sum(x),)
cls={}
for d in itertools.product((-1,0,1),repeat=4):
    if d>=(0,0,0,0) or True:
        if sum(d)<0 or (sum(d)==0 and d<(0,0,0,0)): continue
        o=tuple(sorted(d[1:]));cls.setdefault(('same',d[0],o),(d,0))      # both in family 0
        for j in (1,):                                                        # families 0 and 1
            cls.setdefault(('diff',d[0],d[1],tuple(sorted(d[2:]))),(d,1))
L=sorted(cls.items(),key=str)[part::of];one=-1.028
for k,(d,j) in L:
    if time.time()-t0>100: print('time');break
    x=(0,0,0,6);y=tuple(a+b for a,b in zip(x,d));h={}
    for z,f in ((x,0),(y,j)):
        q=list(h.get(lb(z),(0,0,0,0)));q[f]+=1;h[lb(z)]=tuple(q)
    w=Heights(n,TM,h)
    try: p=price(w)
    except np.linalg.LinAlgError: p=(float('nan'),0,0,99)
    print(k[0],d,'binding %.3f'%(p[0]-2*one),'not real',p[3],'not unique',p[1],flush=True)
