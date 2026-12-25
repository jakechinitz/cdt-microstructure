"""Local comparison with paired starts, one process at a time. No CDT run I/O."""
from pathlib import Path
import os,sys,subprocess,json,hashlib,time
BASE=Path(__file__).resolve().parent
BIN=Path(os.environ.get('NET3_BIN',str(Path(os.environ.get('LOCALAPPDATA','.'))/'CodexNet3Tools')))
ext='.exe' if os.name=='nt' else ''
out=BASE/'pilot'
def call(exe,args,frames=None):
    env=os.environ.copy()
    env.pop('NET3_FRAMES',None)
    if frames is not None:
        if frames.exists():raise FileExistsError(frames)
        env['NET3_FRAMES']=str(frames)
    p=subprocess.run([str(BIN/(exe+ext)),*map(str,args)],env=env,check=True,stdout=subprocess.PIPE,
                       creationflags=0x40 if os.name=='nt' else 0)
    return p.stdout
def trace(f):return [json.loads(line) for line in f.read_bytes().splitlines()]
def smallcheck():
    out.mkdir(exist_ok=True)
    args=[4,12,3,1,1,24,24,24121]
    orig=call('net3_original',args)
    dry=call('net3_observed',args)
    f=out/'check.jsonl'
    wet=call('net3_observed',args,f)
    assert orig==dry==wet and len(trace(f))==9
    print('All console bytes match for original, capture disabled, and capture enabled.',flush=True)
    (out/'check.txt').write_bytes(orig)
def go(seed,bits):
    args=[4,12,bits,1,1,800,24,seed]
    f=out/f'seed{seed}_b{bits}.jsonl'
    t=time.time()
    if f.exists():
        assert len(trace(f))==9 and f.with_suffix('.txt').exists()
    else:
        print('begin',args,flush=True)
        log=call('net3_observed',args,f)
        with f.with_suffix('.txt').open('xb') as target:target.write(log)
        print('seconds',round(time.time()-t,1),log.decode().splitlines()[-1],flush=True)
    cur=trace(f)
    assert [r['w'] for r in cur]==list(range(24,825,100))
    assert cur[0]==trace(out/f'seed{seed}_b3.jsonl')[0]
    if seed==24121:assert cur[0]==trace(out/'check.jsonl')[0]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    if sys.argv[1:]==['check']:smallcheck()
    else:
        for seed in (24121,24122):
            for bits in (3,4,5,2):go(seed,bits)
