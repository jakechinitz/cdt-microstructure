from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
jobs=[(10,500,734,2),(10,512,299,0),(10,1000,826,2),(6,350,947,0),(5,300,213,0),(4,240,584,1)]
def test(z):
 n,t,s,h=z
 args=[str(Path('guarded.exe').resolve()),str(n),'0',str(t),'6',str(s),'1.3862943611198906',str(h),f'held{s}.txt','12','2',str(n)]
 a=subprocess.check_output(args,text=True)
 with open(f'held{s}.log','x') as f:f.write(a)
 print(n,t,s,a.splitlines()[-1],flush=True)
if __name__=='__main__':
 with ThreadPoolExecutor(3) as ex:list(ex.map(test,jobs))
 from integer_period import count
 for n,t,s,h in jobs+[(10,2000,10,2)]:
  size,a,b=count(Path('test10.txt' if s==10 else f'held{s}.txt'))
  print(n,t,s,size,a[0],b[0],flush=True)
  assert a[0]==n
