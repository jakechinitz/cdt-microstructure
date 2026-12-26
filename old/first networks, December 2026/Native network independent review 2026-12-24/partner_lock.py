"""Make a test copy from the exact net4 source, with one disabled proposal and extra checks."""
from pathlib import Path
import hashlib,subprocess,os,sys
src=Path('../Native network toy 2026-12-23/net4.c')
data=src.read_bytes()
assert hashlib.sha256(data).hexdigest().upper()=='E0BD7C499F307C311CD862B5784F122CCF5C1EF67B7463E6BF314CF646B8A051'
code=data.decode()
pick='else{if(!pick(t0,&a,&p,&a2,&p2))continue;h=al[p][p2][R(3)];}'
report='static void report(long w,double acc){'
assert code.count(pick)==code.count(report)==1
code=code.replace(pick,'else{continue;}').replace(report,report+"""
  for(int t=0;t<T;t++)for(int a=0;a<n;a++)for(int p=0;p<4;p++){
    int X=a%L,Y=a/L%L,Z=a/L/L;
    if(p==1)X=(X+1)%L;if(p==2)Y=(Y+1)%L;if(p==3)Z=(Z+1)%L;
    if(nb[t][a][p]!=X+L*(Y+L*Z)||P[gg[t][a][p]][p]!=p){puts("BAD matching");exit(1);}
  }
""")
folder=Path(os.environ['LOCALAPPDATA'])/'CodexNet3Tools'
def run(args):
    return subprocess.run(list(map(str,args)),stdout=subprocess.PIPE,check=True,
             creationflags=0x40 if os.name=='nt' else 0).stdout
for key in ['locked','original']:
    path=folder/('turncontrol_'+key+'.c')
    path.write_bytes(code.encode() if key=='locked' else data)
    exe=path.with_suffix('.exe')
    run([folder/'ziglang/zig.exe','cc','-O3',path,'-o',exe])
    for seed in (241231,241232):
        args=[exe,4,24,.388,1,1,160,0,seed,3]
        print(key,seed,flush=True)
        b=run(args)
        assert b.count(b'space loops/cell')==9 and b'BAD' not in b
        if key=='locked':assert b.count(b'swapped per step 0.000')==9
        print(b.decode().strip(),flush=True)
