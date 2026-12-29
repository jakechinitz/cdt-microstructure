"""Gate and archival restart checks, no simulation proposals."""
from fresh200k import *
ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
q=preflight()
flat=np.full((half,80),800.)
bulge=flat.copy();bulge[:,:20]=2000.;bulge[:,20:]=400.
rise=np.vstack([flat,bulge]);fall=rise[::-1];steady=np.vstack([flat,flat])
for a,b,want in [(rise,rise,True),(rise,fall,False),(fall,rise,False),(rise,steady,False),(steady,steady,False)]:
    check(decide((a,b))['extend_both']==want,'window gate')
check((gate0-first)*4==30000 and (stop-first)*4==50000 and (end-first)*4==200000 and stop-gate0==2*half,'off by one')
print('joint gate and timing OK',flush=True)
k=2000
c=src/f'block_{k:08d}'
m=verify_checkpoint(c,k)
r=next(monitor.stream(src,k-1));checkrow(r,k)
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
