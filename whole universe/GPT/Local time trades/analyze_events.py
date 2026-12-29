import struct
from measure import *
import winding
def unpack(f,checkfull=False):
 n,=struct.unpack('<i',f.read(4));K=set();L={}
 for t in struct.iter_unpack('<5i10b',f.read(30*n)):
  p=t[:5];K.add(tuple(sorted(p)))
  for (x,y),z in zip(C(p,2),t[5:]):
   key=edge(x,y);q=z-1 if x<y else 1-z
   if checkfull:assert L.setdefault(key,q)==q
   else:L[key]=q
 assert len(K)==n
 return K,{k for k,v in L.items() if v},L
def run(s):
 with open(f'back{s}.bin','rb') as f,open(f'events{s}.csv','x',newline='') as out:
  w=csv.writer(out);w.writerow(['sweep','attempt','x','y','S_to_T','anchor','accept_ratio','old','new','old_directed','new_directed','N4','peak_before','peak_after'])
  counts=Counter();n=0
  while h:=f.read(32):
   meta=struct.unpack('<6id',h);after=unpack(f,True);before=unpack(f,True);redo=unpack(f)
   assert after==redo and len(after[0])==len(before[0])
   n+=1;vals=[];peak=[]
   for graph in [before,after]:
    if n%30==1:assert check(graph[0],graph[1])[0]=='ok'
    winding.read=lambda *_:graph
    L=lengths(Path('sample'))
    vals.append((L['shortest'],L['timelike_loop']))
    peak.append(max(Counter(i for simplex in graph[0] for i in simplex).values()))
   w.writerow([*meta,vals[0][0],vals[1][0],vals[0][1],vals[1][1],len(after[0]),*peak])
   counts[vals[0][0]!=vals[1][0],vals[0][1]!=vals[1][1]]+=1
  print(s,n,counts,flush=True)
if __name__=='__main__':
 from concurrent.futures import ProcessPoolExecutor
 with ProcessPoolExecutor(3) as ex:list(ex.map(run,[0,3,6]))
