from ordinary200k import *
import inspect,fresh200k
ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
q=preflight()
check((stop-first)*4==50000 and (end-first)*4==200000 and (end-stop)*4==150000,'wrong duration')
check(fresh200k.held() and not held(),'old watcher must be disabled and new one enabled')
check(ids==(0,2) and record()['schedule']=='fixed_200k','wrong selection')
check(inspect.getsource(block)==inspect.getsource(fresh200k.block) and inspect.getsource(select)==inspect.getsource(fresh200k.select),'dispatch changed')
k=2000
c=src/f'block_{k:08d}'
m=verify_checkpoint(c,k)
r=next(monitor.stream(src,k-1));check(r['epoch']==k and not r['swaps'],'ordinary checkpoint')
check(r['slots']==[t['state'] for t in m['items']],'source log mismatch')
epoch,X,streams,gen=select(c)
check(epoch==k and [d.state(x) for x in X]==[r['slots'][i] for i in ids],'state selection')
seeds=[q['seeds'][i] for i in ids]
ref=np.random.default_rng();ref.bit_generator.state=m['random']
draws=[ref.random() for _ in range(4)]
def fake(x,lam,n,seed,rng,u):
    i=x['id']
    check(i in ids and lam==0 and n==450560 and seed==q['seeds'][i] and rng==m['streams'][i] and u==draws[i],'wrong lane')
    return rng,dict(taken=True,log_ratio=0)
with ThreadPoolExecutor(2) as pool:block(pool,X,streams,gen,seeds,fake)
check(gen.bit_generator.state==ref.bit_generator.state,'random stream')
print('Archived checkpoint, selected IDs, random streams, ordinary settings and two-slot dispatch OK',flush=True)
