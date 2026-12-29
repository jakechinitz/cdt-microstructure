from pathlib import Path
import sys,subprocess
t=Path('../Time circle moves')
def inputs():
 paths=[t/f'old512_{s}_4000_r12_4000.txt' for s in (0,3,6)]
 paths.extend(t/f'v{n}_{s}_2000_r12_2000.txt' for n in (512,2048) for s in (0,3,6))
 paths.extend(Path('../Corrected universe screen')/f'n{n}_{s}_b1.txt' for n in (512,2048) for s in (0,3,6))
 return paths
if __name__=='__main__':
 with open('audit.csv','x') as f, open('traces.csv','x') as g:
  print('id,N4,probes,s2,s3,s4,t2,t3,t4,error',file=f)
  print('id,spatial,k,x,y,B,hS,hT,A',file=g,flush=True)
  for j,path in enumerate(inputs(),10):
   a=subprocess.check_output([str(Path('audit_trade.exe').resolve()),str(path),str(j)],stderr=g,text=True)
   print(a.strip(),file=f,flush=True);print(a.strip(),flush=True)
