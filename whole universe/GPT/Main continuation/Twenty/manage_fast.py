import os, time, math, subprocess as sp, struct, json, msvcrt, sys, csv, hashlib
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
from prepare_install import install
os.chdir(Path(__file__).resolve().parent)
binary='native_fast20.exe'
buildhash='1217c4f4f0b6da87c3cfe786e89982b2f8c41ecd9dec20bd4618f82345c74703'
assert hashlib.sha256(Path(binary).read_bytes()).hexdigest()==buildhash
limit=100000
offset={'even4096':0,'hump4096':0}
def stamp():return datetime.now().isoformat(timespec='seconds')
def state(p):
 b=Path(p).read_bytes()
 assert len(b)==720344
 a=struct.unpack_from('<q8QQ8qdii',b)
 bins=struct.unpack_from('<20i',b,152+8+120000+600000)
 assert sum(bins)==a[-1] and min(bins)>0
 return dict(sweep=a[0],time=a[-3],hits=list(a[10:12]),N0=a[-2],N4=a[-1],bins=list(bins))
def record(name):
 p=sorted(Path('verified').glob(name+'_*.json'))
 return json.loads(p[-1].read_text()) if p else None
def rows(p):
 with p.open() as f:return list(csv.reader(f))
def checkvol(r):
 assert len(r)==25
 v=list(map(int,r[5:]))
 assert sum(v)==int(r[1]) and min(v)>0
 z=sum(x*complex(math.cos(i*math.pi/10),math.sin(i*math.pi/10)) for i,x in enumerate(v))
 assert abs(abs(z)/int(r[1])-float(r[3]))<5.01e-6
def validate(name,stem,a,b,checkpoint):
 s=state(checkpoint)
 assert s['sweep']==b
 for ext,stride in [('vol',10),('csv',100),('geom',100)]:
  rr=rows(Path(stem+'.'+ext))
  assert [int(r[0]) for r in rr]==list(range((a//stride+1)*stride,b+1,stride)),(stem,ext)
  if ext=='vol':
   v={int(r[0]):r for r in rr}
   for r in rr:checkvol(r)
   t=rr[-1]
   assert s['bins']==list(map(int,t[5:])) and (s['N4'],s['N0'])==(int(t[1]),int(t[2]))
  else:
   for r in rr:
    u=v[int(r[0])]
    assert u[1]==r[1]
    if ext=='csv':assert u[2]==r[2] and u[4]==r[3]
    else:
     m=int(r[1])
     assert int(r[7])==0 and abs(float(r[2])-(math.log(4)*int(u[2])-.8*m-.02*(m-int(name[-4:]))**2))<1e-6,r
 return s
def lane(n):
 target=int(n[-4:])
 prev=record(n)
 assert prev and hashlib.sha256(Path(prev['state']).read_bytes()).hexdigest()==prev['sha256']
 assert state(prev['state'])['sweep']==prev['sweep']==offset[n]+prev['completed']
 print(stamp(),n,'restoring',prev['state'],prev['sweep'],binary,flush=True)
 p=prev['state'] if prev else 'seeds/'+n+'.state'
 a=0 if p=='-' else state(p)['sweep']
 while a<offset[n]+limit:
  if paused():return False
  batch=(100 if prev is None else 800)
  b=min(a+batch,offset[n]+limit)
  stem='work/'+n+'_'+str(time.time_ns())
  t=time.time()
  cmd=['native_fast20.exe',stem,'=7','812121','1e9',str(b),str(target),'1',p]
  log(stamp(),n,'starting',a,'to',b,stem,flush=True)
  with open(stem+'.err','xb') as err:
   sp.run([str(Path('native_fast20.exe').resolve())]+cmd[1:],stderr=err,stdin=sp.DEVNULL,stdout=sp.DEVNULL,check=True,creationflags=sp.IDLE_PRIORITY_CLASS|sp.CREATE_NO_WINDOW)
  out=stem+'.state'
  key='_%07d'%a
  s=validate(n,stem+key,a,b,out)
  if p!='-':assert all(x>=y for x,y in zip(s['hits'],state(p)['hits']))
  for ext in ('vol','geom','csv','len'):
   install('data/'+n+key+'.'+ext,Path(stem+key+'.'+ext).read_bytes())
  prev=dict(s,engine=binary,engine_sha256=buildhash,source_sha256=prev['sha256'],begin=a,completed=b-offset[n],seconds=time.time()-t,finished=stamp(),state=out,source=p,sha256=hashlib.sha256(Path(out).read_bytes()).hexdigest())
  tmp=Path(stem+'.tmp')
  tmp.write_text(json.dumps(prev,indent=2))
  tmp.rename(Path('verified',n+'_%07d.json'%b))
  log(stamp(),n,'verified',prev['completed'],'of',limit,'seconds',round(prev['seconds'],1),flush=True)
  p=out
  a=b
 return True
import threading
console=threading.Lock()
def log(*args,**kw):
 with console:print(*args,**kw)
def paused():
 return Path('../PAUSE').exists() or Path('PAUSE').exists()
def ready(parent=Path('..')):
 for n,base in [('even2048',0),('hump2048',100000)]:
  p=parent/'verified'/(n+'_%07d.json'%(base+100000))
  if not p.is_file():return False
  z=json.loads(p.read_text())
  assert z['completed']==100000 and z['sweep']==base+100000
  assert z['sha256']==hashlib.sha256((parent/z['state']).read_bytes()).hexdigest()
 return True
def preflight():
 for n in offset:
  initial=state('seeds/'+n+'.state')
  assert initial['sweep']==0 and initial['N4']==(3920 if n=='even4096' else 1024)
  for b in (100,200):
   stem='pilot/'+n+'_'+str(b)
   z=validate(n,stem+'_%07d'%(b-100),b-100,b,stem+'.state')
   assert abs(z['N4']-4096)<80
  log(stamp(),n,'passed 100 + 100 restart, seed bins',initial['bins'],flush=True)
def main():
 with open('controller.lock','a+b') as lock:
  lock.seek(0);msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
  for k in ['LL','KK','DD']:os.environ.pop(k,None)
  for d in ('work','verified','data'):Path(d).mkdir(exist_ok=True)
  preflight()
  log(stamp(),'20 layers queued. Waiting for both 2048 checkpoints at 100000 verified sweeps each.',flush=True)
  while not ready():
   if paused():return
   time.sleep(15)
  if paused():return
  log(stamp(),'2048 pair complete, activating both 4096 x 20 chains.',flush=True)
  with ThreadPoolExecutor(2) as pool:
   done=list(pool.map(lane,offset))
  if not all(done):return
  with open('width_4096_'+str(time.time_ns())+'.txt','x') as f:
   sp.run([sys.executable,'-B','width.py',str(1/3),'data/even4096','data/hump4096'],stdout=f,check=True)
  log(stamp(),'both 20-layer runs finished',flush=True)
if __name__=='__main__':main()
