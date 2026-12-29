from seams import *
import json,subprocess,csv,math
with open('routes.csv','x',newline='') as out:
 w=csv.writer(out)
 w.writerow(['start','step','N4','N0','ratio','odd','arrow','causal'])
 for i in (0,3,6):
  z=json.load(open(f'bridge{i}.json'));f=Path(z['source']);k=len(z['sequence'])
  p=subprocess.check_output([str(Path('retrace.exe').resolve()),str(i)],text=True)
  a=[data(f)];ls=[lengths(f)['shortest']]
  for row in p.splitlines():
   n=int(row.split(',')[0]);q=Path(f'path{i}_{n}.txt');J,D=data(q)
   a.append((J,D))
   assert verify(J,D)[0]=='ok'
   L=lengths(q);ls.append(L['shortest'])
   w.writerow([i,*row.split(','),L['shortest'],L['timelike_loop'],True])
  assert a==a[::-1] and ls[k]==z['after'] and ls[k]>ls[0]
  print(i,ls,'weight',math.exp(z['logW']))
