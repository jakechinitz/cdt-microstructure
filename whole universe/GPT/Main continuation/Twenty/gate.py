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
