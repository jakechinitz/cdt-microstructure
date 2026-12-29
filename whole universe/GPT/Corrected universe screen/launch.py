from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,sys,time
def fname(t,s,b):return f'n{t}_{s}_b{b}'
def run(x):
    t,s,b,length=x
    name=fname(t,s,b)
    rng=t*131+991*s+11939*(b+1)
    args=[str(Path('screen.exe').resolve()),str(t),str(s),str(rng),str(length),name+'.txt',name+'_mid.txt']
    if b:
        inp=fname(t,s,b-1)+'.txt';assert Path(inp).is_file()
        args.append(inp)
    assert not any(Path(z).exists() for z in args[5:7])
    with open(name+'.csv','x') as f:
        st=time.monotonic()
        subprocess.run(args,stdout=f,check=True)
        print(name,round(time.monotonic()-st,1),flush=True)
if __name__=='__main__':
    b,length=map(int,sys.argv[1:3]);ts=list(map(int,sys.argv[3:])) or [512,1024,2048,4096,8192]
    jobs=[(t,s,b,length) for t in ts for s in (0,3,6)]
    with ThreadPoolExecutor(3) as ex:list(ex.map(run,jobs))
