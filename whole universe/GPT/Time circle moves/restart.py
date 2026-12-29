from launch_tent import *
def job(s):
 t=512;sw=4000
 base=Path('../Corrected universe screen')/f'n{t}_{s}_b1.txt'
 n=f'old{t}_{s}_{sw}_r12'
 args=[str(Path('run.exe').resolve()),str(t),str(s),str(8791+13*s),str(sw),'12',n,str(base)]
 with open(n+'.csv','x') as f:
  subprocess.run(args,check=True,stdout=f)
  print(n,flush=True)
with ThreadPoolExecutor(3) as ex:list(ex.map(job,[0,3,6]))
