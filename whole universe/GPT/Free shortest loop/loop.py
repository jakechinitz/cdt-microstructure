from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys,subprocess,csv
src=Path('../Contact bridge')
starts=['s_thin_on_6000','s_spread_on_6000','w0w1_on_1500','w1w1_on_1500']
names=['thin_on','spread_on','contactA_on','contactB_on']
def build(zig):
    def put(f,s):
        p=Path(f)
        if not p.exists():p.write_text(s)
        assert p.read_text()==s
    put('angle.dat',(src/'angle.dat').read_text())
    a=(src/'bridge.c').read_text().replace('#include "scan_kernel.h"','#include "../Contact bridge/scan_kernel.h"\n#include "length.h"').replace('#include "bridge.h"','#include "../Contact bridge/bridge.h"').replace('#include "audit.h"','#include "../Contact bridge/audit.h"')
    a=a.replace('if(!wit_ok())exit(12);','if(strictPeriod&&!wit_ok())exit(12);lengths(sw);')
    a=a.replace('assert(argc==15);','assert(argc==16);strictPeriod=atoi(argv[15]);')
    a=a.replace('assert(has_loop() && nv+N0==MV);','assert(nv+N0==MV);if(strictPeriod)assert(has_loop());else FIX=0;')
    a=a.replace('char fn[240];','char fn[240];sprintf(fn,"%s.lengths",argv[7]);lengthFile=fopen(fn,"wx");assert(lengthFile);')
    a=a.replace('fclose(tr);','fclose(lengthFile);fclose(tr);')
    # Remove the requirement for an initial length-10 witness, including on restart.
    a=a.replace('#include "../Concentration/read_seed.h"','#include "start.h"')
    put('start.h',Path('../Concentration/read_seed.h').read_text().replace('assert(has_loop());','if(strictPeriod)assert(has_loop());'))
    assert 'else FIX=0' in a and 'lengths(sw)' in a
    put('loop.c',a)
    subprocess.run([zig,'cc','-O3','-march=native','loop.c','-o','loop.exe'],check=True)
def run(stem,start,seed,sweeps=6000,strict=0):
    cmd=['./loop.exe',1024,-1,seed,-sweeps,6,10,stem,1,start,1,1,.02,1,2,strict]
    with open(stem+'.csv','x') as f,open(stem+'.times','x') as e:
        subprocess.run(list(map(str,cmd)),stdout=f,stderr=e,check=True)
    print(stem,'finished',flush=True)
def test():
    run('strict',Path('../Paired faces/witness0_0'),460122,100,1)
    for ext in ['.bin','.geom','.csv','.events']:assert (src/('m0_plain_on'+ext)).read_bytes().startswith(Path('strict'+ext).read_bytes())
    for i,s in enumerate(starts):
        p='smoke'+str(i)
        run(p,src/s,706331+i,20)
        assert min(list(map(int,open(p+'.lengths').readline().strip().split(',')))[2:])==[10,10,9,9][i]
if __name__=='__main__':
    if 'test' in sys.argv:build(sys.argv[1]);test()
    if 'main' in sys.argv:
        with ThreadPoolExecutor(3) as ex:list(ex.map(lambda i:run(names[i],src/starts[i],706331+i),[0,2,1,3]))
