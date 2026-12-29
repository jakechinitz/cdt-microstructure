from pathlib import Path
import sys,subprocess
base=Path('../Replica exchange')
def put(fn,s):
    p=Path(fn)
    if not p.exists():p.write_text(s)
    assert p.read_text()==s
def build(zig):
    for f in ['length.h','start.h','batch.h','angle.dat']:put(f,(base/f).read_text())
    a=(base/'exchange.h').read_text().split('int main(int argc')[0]
    a=a.replace('static double phaseR','static int interval[MC];\nstatic double phaseR')
    a=a.replace('for(int i=0;i<N4;i++)v[(ht[i]%BINS+BINS)%BINS]++;','for(int i=0;i<N4;i++){interval[alive[i]]=(ht[i]%BINS+BINS)%BINS;v[interval[alive[i]]]++;}')
    assert 'interval[alive[i]]' in a
    put('exchange.h',a)
    put('transfer.c',(base/'ladder.c').read_text()+'\n#include "transfer.h"\n')
    subprocess.run([zig,'cc','-O3','-march=native','transfer.c','-o','transfer.exe'],check=True)
if __name__=='__main__':build(sys.argv[1])
