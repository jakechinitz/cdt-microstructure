from seams import *
import math,subprocess,csv
def control(name,sign):
 out=subprocess.check_output([str(Path('test.exe').resolve()),str(sign),name],text=True)
 ratios=[float(r.split()[-1]) for r in out.splitlines()]
 frames=[];results=[]
 for k in range(11):
  p=Path(name+'_'+str(k)+'.txt')
  K,d=data(p);assert verify(K,d)[0]=='ok'
  L=lengths(p);frames.append((K,d))
  results.append(dict(branch=sign,step=k,N4=len(K),N0=len(facets(K,1)),shortest=L['shortest'],directed=L['timelike_loop'],ratio=ratios[k-1] if k else ''))
 for k in range(5):
  assert frames[k]==frames[10-k] and abs(ratios[k]*ratios[9-k]-1)<1e-10
  K,d=frames[k];J,D=frames[k+1];x=k
  relevant=list(splits(facets(K,1)[x,],x,d))
  f=0
  for side,n in relevant:
   if tent(K,d,x,side.__contains__)==(J,D):f+=1
  assert f==1
  qf=len(facets(K,1)[x,])/(10*len(K))/(2 if k else 1)
  qb=len(facets(J,1)[x,])/(10*len(J))
  delta=math.log(4)-.8*(len(J)-len(K))-.0005*((len(J)-80)**2-(len(K)-80)**2)
  assert abs(qb/qf*math.exp(delta)-ratios[k])<1e-10
 print(name,[(a['shortest'],a['directed']) for a in results])
 return results
if __name__=='__main__':
 r=control('checkA',-1)+control('checkB',1)
 with open('control.csv','x',newline='') as f:
  w=csv.DictWriter(f,fieldnames=r[0]);w.writeheader();w.writerows(r)
