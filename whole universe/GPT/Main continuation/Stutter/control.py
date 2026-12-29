from pathlib import Path
import os, time, hashlib, subprocess as sp, sys, json, math, struct, msvcrt,threading
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
os.chdir(Path(__file__).resolve().parent)
cases={'stress':('.15',729105),'reference':('.40',729106)}
goal=100000
lock=threading.Lock()
def log(*args):
 with lock:print(datetime.now().isoformat(timespec='seconds'),*args,flush=True)
def paused():return Path('PAUSE').exists() or Path('../PAUSE').exists()
def ready(parent=Path('..')):
 for n,base in [('even2048',0),('hump2048',100000)]:
  p=parent/'verified'/(n+'_%07d.json'%(base+goal))
  if not p.is_file():return False
  z=json.loads(p.read_text())
  assert z['completed']==goal and z['sweep']==base+goal
  assert z['sha256']==hashlib.sha256((parent/z['state']).read_bytes()).hexdigest()
 return True
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def verify(n,stem,a,b):
 delta=float(cases[n][0])
 f=stem+'_%07d'%a
 for ext,freq in [('vol',10),('csv',100),('geom',100)]:
  r=[line.split(',') for line in Path(f+'.'+ext).read_text().splitlines()]
  assert [int(x[0]) for x in r]==list(range(a+freq,b+1,freq))
  if ext=='vol':
   v={int(x[0]):x for x in r}
   assert all(len(x)==15 and sum(map(int,x[5:]))==int(x[1]) for x in r)
  if ext=='csv':assert all(float(x[9])==0 and x[1:3]==v[int(x[0])][1:3] for x in r)
  if ext=='geom':
   for x in r:
    m=int(x[1]);vtx=int(v[int(x[0])][2]);c=list(map(int,x[7:]))
    assert sum(c[:6])==m==c[3]+c[5]
    assert abs(float(x[2])-((2.2+6*delta)*vtx-.8*m-delta*c[3]-.02*(m-2048)**2))<1e-6
 p=Path(stem+'.state');raw=p.read_bytes()
 assert len(raw)==720304 and struct.unpack_from('<q',raw)[0]==b
 assert list(struct.unpack_from('<10i',raw,720160))==list(map(int,v[b][5:]))
 assert not any(struct.unpack_from('<8q',raw,80))
 data=Path(f+'.bin').read_bytes();pos=0
 for sw in range((a//200+1)*200,b+1,200):
  i,m=struct.unpack_from('<ii',data,pos);assert i==sw and m==int(v[sw][1]);pos+=8+30*m
 assert pos==len(data)
 return dict(state=str(p),sha256=digest(p),sweep=b,begin=a,bin=f+'.bin',delta=delta)
def chunk(n,stem,a,b,p):
 d,seed=cases[n]
 cmd=[str(Path('control.exe').resolve()),stem,'=7',str(seed),'1e9',str(b),'2048','0',p]
 t=time.time()
 with open(stem+'.err','xb') as err:
  sp.run(cmd,check=True,env=dict(os.environ,KK='2.2',DD=d,LL='1'),stderr=err,stdout=sp.DEVNULL,stdin=sp.DEVNULL,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
 z=verify(n,stem,a,b);z['seconds']=time.time()-t
 return z
def lane(n):
 files=sorted(Path('verified').glob(n+'_*.json'))
 a=0;p='-'
 if files:
  z=json.loads(files[-1].read_text());a=z['sweep'];p=z['state'];assert digest(p)==z['sha256']
 while a<goal:
  if paused():return False
  b=min(goal,a+(2000 if a else 200))
  stem='work/'+n+'_'+str(time.time_ns())
  log(n,'starting',a,b)
  z=chunk(n,stem,a,b,p)
  tmp=Path(stem+'.tmp');tmp.write_text(json.dumps(z));tmp.rename('verified/'+n+'_%07d.json'%b)
  log(n,'verified',b,'in',round(z['seconds'],1),'s')
  a=b;p=z['state']
 return True
def pilot(n):
 p='-'
 for a in (0,100):
  z=chunk(n,'pilot/'+n+str(a),a,a+100,p);p=z['state']
 log(n,'test and restart passed',z)
def main():
 with open('controller.lock','a+b') as f:
  f.seek(0);msvcrt.locking(f.fileno(),msvcrt.LK_NBLCK,1)
  for d in ['work','verified']:Path(d).mkdir(exist_ok=True)
  for n in cases:
   for a in (0,100):verify(n,'pilot/'+n+str(a),a,a+100)
  log('Waiting for both 2048 completions. Two controls next, then 20-layer 4096.')
  while not ready():
   if paused():return
   time.sleep(12)
  with ThreadPoolExecutor(2) as pool:done=list(pool.map(lane,cases))
  if not all(done) or paused():return
  log('Controls verified, handing two slots to 20-layer comparison')
  d=Path('../Twenty').resolve()
  if (d/'PAUSE').exists():return
  stem='after_controls_'+str(time.time_ns())
  with (d/(stem+'.log')).open('xb') as out,(d/(stem+'.err')).open('xb') as err:
   proc=sp.Popen([sys.executable,'-B','-u','manage20.py'],cwd=d,stdout=out,stderr=err,stdin=sp.DEVNULL,creationflags=sp.CREATE_NO_WINDOW)
   log('20-layer controller',proc.pid)
   assert proc.wait()==0
  log('20-layer controller exited')
if __name__=='__main__':
 if sys.argv[1:]==['pilot']:
  Path('pilot').mkdir(exist_ok=True)
  with ThreadPoolExecutor(2) as pool:list(pool.map(pilot,cases))
 else:main()
