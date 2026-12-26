psrc=open('/tmp/pairs/p3.py').read();exec(psrc.split("idg=PERM.index")[0]);exec("def allswitch"+psrc.split("def allswitch")[1].split("lv={key(start)")[0]);exec("def descr"+psrc.split("def descr")[1].split("for step in")[0])
def pieces(s):
    n=len(s)//4;out=[]
    for c in comps(s):
        A_=[x for x in c if x<n];B_=[x-n for x in c if x>=n]
        if len(A_)!=len(B_): return None
        ra={a:i for i,a in enumerate(A_)};rb={b:i for i,b in enumerate(B_)};out.append({(ra[a],p):(rb[b],g) for (a,p),(b,g) in s.items() if a in ra})
    return out
def clean(s):
    q=pieces(s);return q is not None and all(closed(x) and holes(x)==(0,0,0,0) for x in q)
start=load('/tmp/begin/w10_10.txt')
def search(strict,beam,tmax):
    t0=time.time();seen={key(start)};lv={key(start):(start,())}
    for step in range(1,17):
        nx={};c=Counter()
        for k,(s,path) in lv.items():
            lid,E=loopid(s)
            for m,z in allswitch(s,lid):
                if not closed(z): continue
                d=nloops(z)-E;law=d==2*shared(s,z,m,lid)-6
                kk=key(z)
                if kk in seen: continue
                if strict and not (law and clean(z)): c['rejected']+=1;continue
                seen.add(kk);nx[kk]=(z,path+((d,len(comps(z)),nloops(z)),))
            if time.time()-t0>tmax: break
        if not nx: print('  no further web at step',step,dict(c));return None
        r=sorted(nx.items(),key=lambda q:(-len(comps(q[1][0])),-nloops(q[1][0])));lv=dict(r[:beam]);b=r[0][1];print('  step',step,'new',len(nx),'best: pieces',len(comps(b[0])),descr(b[0]),'%.0fs'%(time.time()-t0),flush=True)
        if len(comps(b[0]))==5: print('  FOUND. change in loops, pieces, loops after each step (from web back to pairs):',b[1]);return b
        if time.time()-t0>tmax: return None
print('strict');b=search(True,25,120);pickle.dump(b,open('/tmp/pairs/strict.pkl','wb'))
if b is None: print('relaxed');b=search(False,10,140);pickle.dump(b,open('/tmp/pairs/relaxed.pkl','wb'))
