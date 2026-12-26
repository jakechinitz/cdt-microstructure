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
LAST={}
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
        LAST[step]=[q[1] for q in r[:beam]]
        if step==13: return None

import collections
def closure(starts,cap=60000,tm=100):
    t0=time.time();seen={key(x):(x,0) for x in starts};todo=collections.deque(seen)
    while todo and time.time()-t0<tm:
        k=todo.popleft();s,dist=seen[k];lid,E=loopid(s)
        for m,z in allswitch(s,lid):
            if not closed(z): continue
            kk=key(z)
            if kk in seen: continue
            if nloops(z)-E!=2*shared(s,z,m,lid)-6 or not clean(z): continue
            seen[kk]=(z,dist+1);todo.append(kk)
    return seen,not todo
kinds=pickle.load(open('/tmp/pairs/kinds.pkl','rb'));hf={}
for k,v in kinds.items():
    for x in v:
        if clean(x): hf.setdefault(key(x),(x,k))
print('hole-free pairs, kinds:',[(k[1][0],'points',k[1][1],'loops') for k in hf.values()])
pc,fin=closure([x for x,k in hf.values() if k[1]==6][:1]);print('from the 6-loop pair, switches inside the pair reach',len(pc),'kinds, all found',fin,[nloops(x)-4 for x,_ in pc.values()])
prs=[x for x,k in hf.values()];st=[]
for i,x in enumerate(prs):
    for y in prs[:i+1]: st.append({**{(0,p):v for (a_,p),v in x.items()},**{(1,p):(1,v[1]) for (a_,p),v in y.items()}})
c4,fin4=closure(st);print('any two hole-free pairs: webs of 4 cells reachable without holes',len(c4),'all found',fin4,flush=True)
c4one={k for k,(x,d) in c4.items() if len(comps(x))==1};pc={k:(x,0) for k,(x,_) in hf.items()}
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): search(True,16,300)

hit=None
for st in (13,12):
    for z,path in LAST.get(st,[]):
        if len(comps(z))<4: continue
        q=pieces(z);four=[x for x in q if len(x)==8]; twos=[x for x in q if len(x)==4]
        if len(four)==1 and key(four[0]) in c4one and all(key(x) in pc for x in twos): hit=(st,c4[key(four[0])][1],[pc[key(x)][1] for x in twos],path);break
    if hit: break
print('clean chain complete:',bool(hit),hit and 'switches: %d + %d for the last four cells + %s to turn the pairs into 6-loop pairs = %d'%(hit[0],hit[1],hit[2],hit[0]+hit[1]+sum(hit[2])));print(hit and hit[3])
