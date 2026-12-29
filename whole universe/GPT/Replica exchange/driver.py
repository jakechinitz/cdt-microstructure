from pathlib import Path
import sys,subprocess,csv,math
from concurrent.futures import ThreadPoolExecutor
group=Path('../Grouped contacts');src=Path('../Contact bridge');old=Path('../Free shortest loop')
sys.path.append(str(old))
from loop import names,starts
def put(p,s):
    p=Path(p)
    if not p.exists():p.write_text(s)
    assert p.read_text()==s
def build(zig):
    for n in ['angle.dat','length.h','start.h']:put(n,(old/n).read_text())
    a=(group/'group.c').read_text().split('int main(int argc')[0]
    assert '#include "batch.h"' in a
    b=(group/'batch.h').read_text().replace(' fprintf(batches,"%d,%d,%d',' if(!batches)return accept;\n fprintf(batches,"%d,%d,%d',1)
    assert 'if(!batches)' in b
    put('batch.h',b);put('ladder.c',a+'#include "exchange.h"\n')
    subprocess.run([zig,'cc','-O3','-march=native','ladder.c','-o','ladder.exe'],check=True)
def run(i,stem,n,replay=0):
    cmd=['./ladder.exe',stem,src/starts[i],706331+i if replay else 931741+i,n,replay]
    with open(stem+'.csv','x') as f,open(stem+'.times','x') as err:
        subprocess.run(list(map(str,cmd)),stdout=f,stderr=err,check=True)
    print(stem,Path(stem+'.times').read_text().splitlines()[-1],flush=True)
def test(zig):
    build(zig)
    run(0,'replay',10,1)
    for ext in ['.bin','.geom','.lengths']:
        assert (group/(names[0]+ext)).read_bytes().startswith(Path('replay'+ext).read_bytes()),ext
    run(2,'pilot',10)
if __name__=='__main__':
    if 'test' in sys.argv:test(sys.argv[1])
    if 'main' in sys.argv:
        with ThreadPoolExecutor(4) as ex:list(ex.map(lambda i:run(i,names[i],300),range(4)))
